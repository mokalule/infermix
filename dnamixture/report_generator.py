"""
Formal report generator for InferMix analytical results.

Author: Moses Kalule

This module transforms structured JSON output into a disclosure-style PDF report
with summaries, tables, references, figures, and courtroom-oriented formatting.
"""
from __future__ import annotations

import io
import math
from datetime import datetime
from pathlib import Path
from statistics import median
from typing import Any, Iterable
from xml.sax.saxutils import escape

from dnamixture.r_plot_renderer import pixels_for_mm, render_plot_png

__author__ = "Moses Kalule"


APP_NAME = "InferMix"
REPORT_TITLE = "InferMix Forensic DNA Mixture Interpretation Report"
LOGO_PATH = (
    Path(__file__).resolve().parent.parent
    / "app"
    / "static"
    / "logo"
    / "20260320-073956.jpeg"
)
COURT_NOTE = (
    "This document is formatted for formal disclosure and courtroom review, but final court "
    "submission should only occur after analyst review, technical review, and confirmation that "
    "the workflow is validated under the laboratory's SOPs, accreditation scope, and applicable "
    "quality requirements."
)

BRAND_COLORS = {
    "primary": "#2E86AB",
    "secondary": "#A23B72",
    "accent": "#F18F01",
    "dark": "#1F2937",
    "muted": "#4B5563",
    "light": "#F8FAFC",
    "border": "#C7D2DE",
    "success": "#2A9D8F",
    "danger": "#C0392B",
}

METHOD_REFERENCES = [
    {
        "id": "R1",
        "title": (
            "SWGDAM Interpretation Guidelines for Autosomal STR Typing by Forensic DNA "
            "Testing Laboratories"
        ),
        "date": "Approved 01/14/2017; revised 06/16/2021",
        "url": "https://www.swgdam.org/_files/ugd/4344b0_413813d3f8e843dfbd9fb3416327db8f.pdf",
    },
    {
        "id": "R2",
        "title": "SWGDAM Guidelines for the Use of Probabilistic Genotyping with Autosomal STR Typing Results",
        "date": "Approved and effective 04/11/2025",
        "url": "https://www.swgdam.org/_files/ugd/4344b0_8fabde7c6aac46e4825d2468aa6763cc.pdf",
    },
    {
        "id": "R3",
        "title": "SWGDAM Guidelines for Reporting Likelihood Ratios",
        "date": "Published on the SWGDAM publications page in 2025",
        "url": "https://www.swgdam.org/publications",
    },
    {
        "id": "R4",
        "title": "SWGDAM Guidelines for the Validation of Probabilistic Genotyping Systems",
        "date": "Approved 06/15/2015",
        "url": "https://www.swgdam.org/_files/ugd/4344b0_22776006b67c4a32a5ffc04fe3b56515.pdf",
    },
    {
        "id": "R5",
        "title": "Guidance Document for the Quality Assurance Standards for Forensic DNA Testing Laboratories",
        "date": "Effective 07/01/2025",
        "url": "https://www.swgdam.org/_files/ugd/4344b0_89b0e185898b42aaabf62f9e0507f23b.pdf",
    },
]


def _coerce_float(value: Any) -> float | None:
    try:
        num = float(value)
    except Exception:
        return None
    if math.isnan(num) or math.isinf(num):
        return None
    return num


def _fmt_num(value: Any) -> str:
    num = _coerce_float(value)
    if num is None:
        return "N/A"
    if num == 0:
        return "0"
    if abs(num) >= 1e4 or abs(num) < 1e-3:
        return f"{num:.3e}"
    return f"{num:.4f}"


def _fmt_pct(value: Any, scale: float = 1.0) -> str:
    num = _coerce_float(value)
    if num is None:
        return "N/A"
    return f"{num * scale:.2f}%"


def _fmt_bool(value: Any) -> str:
    if value is True:
        return "Yes"
    if value is False:
        return "No"
    return "N/A"


def _fmt_list(values: Any) -> str:
    if not isinstance(values, list) or not values:
        return "N/A"
    parts = []
    for value in values:
        number = _coerce_float(value)
        parts.append(_fmt_num(number) if number is not None else str(value))
    return ", ".join(parts)


def _ratio_display(results: dict[str, Any]) -> str:
    ratio_obj = results.get("contributor_ratio")
    if isinstance(ratio_obj, dict) and ratio_obj.get("display"):
        return str(ratio_obj["display"])

    ratio = _coerce_float(results.get("ratio"))
    if ratio is None or ratio <= 0:
        return "N/A"
    return f"{ratio:.2f}:1"


def _ratio_proportion_display(results: dict[str, Any]) -> str:
    proportions = results.get("contributor_proportions")
    if isinstance(proportions, dict) and proportions:
        # Keys may be "Major"/"Minor" (deterministic ratio) or "C1"/"C2" (PG
        # weights); match major/minor case-insensitively before falling back.
        lower_map = {str(label).strip().lower(): value for label, value in proportions.items()}
        if "major" in lower_map and "minor" in lower_map:
            major = _fmt_pct(lower_map.get("major"), scale=100.0)
            minor = _fmt_pct(lower_map.get("minor"), scale=100.0)
            if major != "N/A" and minor != "N/A":
                return f"{major} / {minor}"
        formatted = [
            f"{label} {_fmt_pct(value, scale=100.0)}"
            for label, value in proportions.items()
        ]
        if formatted:
            return " / ".join(formatted)

    ratio = _coerce_float(results.get("ratio"))
    if ratio is None or ratio <= 0:
        return "N/A"
    major = ratio / (ratio + 1.0)
    minor = 1.0 / (ratio + 1.0)
    return f"{_fmt_pct(major, scale=100.0)} / {_fmt_pct(minor, scale=100.0)}"


def _table_style(colors):
    return [
        ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor(BRAND_COLORS["primary"])),
        ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
        ("FONTNAME", (0, 0), (-1, 0), "Helvetica-Bold"),
        ("FONTSIZE", (0, 0), (-1, -1), 8),
        ("LEADING", (0, 0), (-1, -1), 10),
        ("GRID", (0, 0), (-1, -1), 0.25, colors.HexColor(BRAND_COLORS["border"])),
        ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#EEF4FB")]),
        ("VALIGN", (0, 0), (-1, -1), "TOP"),
        ("LEFTPADDING", (0, 0), (-1, -1), 4),
        ("RIGHTPADDING", (0, 0), (-1, -1), 4),
        ("TOPPADDING", (0, 0), (-1, -1), 4),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 4),
    ]


def _make_table(
    headers: list[str],
    rows: Iterable[Iterable[Any]],
    table_cls,
    table_style_cls,
    colors,
    col_widths=None,
    repeat_rows: int = 1,
):
    data = [headers]
    for row in rows:
        data.append([str(cell) if cell is not None else "N/A" for cell in row])
    table = table_cls(data, colWidths=col_widths, repeatRows=repeat_rows)
    table.setStyle(table_style_cls(_table_style(colors)))
    return table


def _grid_best_rows(grid_results: Any) -> list[dict[str, Any]]:
    best_rows: list[dict[str, Any]] = []
    if not isinstance(grid_results, dict):
        return best_rows

    for locus, rows in grid_results.items():
        if not isinstance(rows, list) or not rows:
            continue
        best = max(rows, key=lambda row: _coerce_float((row or {}).get("posterior")) or float("-inf"))
        if isinstance(best, dict):
            best_rows.append({"Locus": locus, **best})
    return best_rows


def _deconvolution_rows(results: dict[str, Any]) -> list[dict[str, Any]]:
    existing = results.get("deconvolution")
    if isinstance(existing, dict):
        ranked = existing.get("allele_ranking")
        if isinstance(ranked, list) and ranked:
            return ranked
    if isinstance(existing, list) and existing:
        return existing

    table = results.get("mixture", {}).get("table") or results.get("table") or []
    if not isinstance(table, list):
        return []

    grouped: dict[str, dict[str, float]] = {}
    for row in table:
        if not isinstance(row, dict):
            continue
        locus = row.get("Locus")
        allele = row.get("Allele")
        coverage = _coerce_float(row.get("Coverage"))
        if locus is None or allele is None or coverage is None:
            continue
        locus_key = str(locus)
        allele_key = str(allele)
        grouped.setdefault(locus_key, {})
        grouped[locus_key][allele_key] = grouped[locus_key].get(allele_key, 0.0) + coverage

    rows_out: list[dict[str, Any]] = []
    for locus in sorted(grouped):
        ranked = sorted(grouped[locus].items(), key=lambda item: (-item[1], item[0]))
        total_cov = sum(cov for _, cov in ranked)
        for rank, (allele, coverage) in enumerate(ranked, start=1):
            rows_out.append(
                {
                    "Locus": locus,
                    "Rank": rank,
                    "Allele": allele,
                    "Coverage": coverage,
                    "Proportion": (coverage / total_cov) if total_cov > 0 else 0.0,
                }
            )
    return rows_out


def _contributor_stats(results: dict[str, Any]) -> list[dict[str, Any]]:
    stats = results.get("contributor_stats")
    return stats if isinstance(stats, list) else []


def _deterministic_deconvolution_rows(results: dict[str, Any]) -> list[list[str]]:
    """Table rows for the coverage-based deterministic deconvolution, if present."""
    decon = results.get("deconvolution")
    if not isinstance(decon, dict):
        return []
    deterministic = decon.get("deterministic")
    if not isinstance(deterministic, dict) or not deterministic.get("available"):
        return []
    rows = []
    for row in deterministic.get("per_locus") or []:
        if not isinstance(row, dict):
            continue
        rows.append(
            [
                row.get("Locus", "N/A"),
                ", ".join(str(a) for a in (row.get("major_alleles") or [])) or "—",
                ", ".join(str(a) for a in (row.get("minor_alleles") or [])) or "—",
                _fmt_pct(row.get("attributed_minor_share"), scale=100.0),
                _fmt_pct(row.get("mean_confidence"), scale=100.0),
                _fmt_pct(row.get("consistency_with_mixture"), scale=100.0),
            ]
        )
    return rows


def _contributor_deconvolution_rows(results: dict[str, Any]) -> list[dict[str, Any]]:
    existing = results.get("deconvolution")
    if isinstance(existing, dict):
        contributor_table = existing.get("contributor_table")
        if isinstance(contributor_table, list) and contributor_table:
            return contributor_table

    contributor_genotypes = (
        results.get("contributor_genotypes")
        or (results.get("pg_enhanced") or {}).get("contributor_genotypes")
        or {}
    )
    if not isinstance(contributor_genotypes, dict) or not contributor_genotypes:
        return []

    observed = {}
    for row in results.get("mixture", {}).get("table", []) or []:
        if not isinstance(row, dict):
            continue
        locus = str(row.get("Locus", "N/A"))
        observed.setdefault(locus, {"alleles": set(), "coverage": 0.0})
        if row.get("Allele") is not None:
            observed[locus]["alleles"].add(str(row.get("Allele")))
        cov = _coerce_float(row.get("Coverage"))
        if cov is not None:
            observed[locus]["coverage"] += cov

    fit_lookup = {
        str(row.get("Locus")): row
        for row in ((results.get("pg_enhanced") or {}).get("locus_fit_summary") or results.get("locus_fit_summary") or [])
        if isinstance(row, dict) and row.get("Locus") is not None
    }

    out_rows = []
    for locus in sorted(contributor_genotypes):
        out_rows.append(
            {
                "Locus": locus,
                "contributors": contributor_genotypes.get(locus) or [],
                "observed_alleles": ", ".join(sorted(observed.get(locus, {}).get("alleles", set()))) or "N/A",
                "total_coverage": observed.get(locus, {}).get("coverage"),
                "expected_total_coverage": _coerce_float(fit_lookup.get(locus, {}).get("ExpectedTotal")),
                "fit_rmse": _coerce_float(fit_lookup.get(locus, {}).get("RMSE")),
                "mean_dropout_prob": _coerce_float(fit_lookup.get(locus, {}).get("MeanDropoutProb")),
            }
        )
    return out_rows


def _coverage_fit_rows(results: dict[str, Any]) -> list[dict[str, Any]]:
    rows = results.get("coverage_fit")
    if isinstance(rows, list) and rows:
        return rows
    pg_rows = (results.get("pg_enhanced") or {}).get("coverage_fit")
    return pg_rows if isinstance(pg_rows, list) else []


def _locus_lr_rows(results: dict[str, Any]) -> list[dict[str, Any]]:
    rows = results.get("locus_lr_contributions")
    if isinstance(rows, list) and rows:
        return rows
    pg_rows = (results.get("pg_enhanced") or {}).get("pg_lr_locus_rows")
    return pg_rows if isinstance(pg_rows, list) else []


def _contributor_labels(rows: list[dict[str, Any]]) -> list[str]:
    labels: list[str] = []
    seen: set[str] = set()
    for row in rows:
        if not isinstance(row, dict):
            continue
        for item in row.get("contributors") or []:
            if not isinstance(item, dict):
                continue
            label = str(item.get("contributor", "")).strip()
            if not label or label in seen:
                continue
            seen.add(label)
            labels.append(label)
    return labels


def _mean_posterior_inclusion(pg: dict[str, Any]) -> float | None:
    inclusion = pg.get("posterior_inclusion") or {}
    if not isinstance(inclusion, dict) or not inclusion:
        return None
    values = [_coerce_float(value) for value in inclusion.values()]
    usable = [value for value in values if value is not None]
    if not usable:
        return None
    return sum(usable) / len(usable)


def _lr_direction(lr: Any) -> str:
    value = _coerce_float(lr)
    if value is None:
        return "unavailable"
    if value > 1:
        return "prosecution"
    if value < 1:
        return "defense"
    return "neutral"


def _lr_strength_text(lr: Any) -> str:
    value = _coerce_float(lr)
    if value is None:
        return "Likelihood ratio was not available for interpretation."
    if value == 1:
        return (
            "Likelihood ratio was neutral, so the evidence is not directionally informative "
            "under the current model."
        )

    if value > 1:
        ratio = value
        direction = "prosecution"
    else:
        ratio = 1.0 / value if value > 0 else float("inf")
        direction = "defense"

    if ratio >= 1e6:
        strength = "very strong"
    elif ratio >= 1e4:
        strength = "strong"
    elif ratio >= 1e2:
        strength = "moderate"
    elif ratio >= 10:
        strength = "limited-to-moderate"
    else:
        strength = "limited"

    return (
        f"Likelihood ratio = {_fmt_num(value)}, which provides {strength} support for the "
        f"{direction} hypothesis relative to the alternative."
    )


def _integrated_conclusion(results: dict[str, Any]) -> list[str]:
    conclusion: list[str] = []

    case_conclusion = results.get("case_conclusion") or {}
    case_overall = case_conclusion.get("overall") if isinstance(case_conclusion, dict) else None
    case_points = case_conclusion.get("points") if isinstance(case_conclusion, dict) else []
    lr = results.get("reference_specific_lr", results.get("lr", results.get("likelihood_ratio")))

    if case_overall:
        conclusion.append(str(case_overall))
        if isinstance(case_points, list):
            for point in case_points:
                if point:
                    conclusion.append(str(point))
    else:
        conclusion.append(_lr_strength_text(lr))

    if (
        results.get("lr_reference_specific") is False
        and _coerce_float(results.get("lr_proxy")) is not None
    ):
        conclusion.append(
            "A deterministic mixture-only LR proxy of "
            f"{_fmt_num(results.get('lr_proxy'))} was also computed for evidence-scale context, "
            "but it is not a reference-specific inclusion statistic."
        )

    ratio_text = _ratio_display(results)
    ratio_props = _ratio_proportion_display(results)
    if ratio_text != "N/A":
        conclusion.append(
            f"Mixture-based contributor ratio estimate was {ratio_text} (major:minor), "
            f"corresponding to approximately {ratio_props}."
        )

    pg = results.get("pg_enhanced") or {}
    if isinstance(pg, dict) and pg:
        parts: list[str] = []
        if pg.get("selection_mode") == "auto" and pg.get("K") is not None:
            parts.append(f"automatic contributor-model selection chose K={pg.get('K')}")
        elif pg.get("K") is not None:
            parts.append(f"the PG model was run at K={pg.get('K')}")

        weights = pg.get("weights_mean") or []
        if isinstance(weights, list) and weights:
            weight_text = ", ".join(
                f"C{i + 1} {_fmt_pct(weight, scale=100.0)}"
                for i, weight in enumerate(weights)
            )
            def _weight_or_neg_inf(weight):
                value = _coerce_float(weight)
                return value if value is not None else float("-inf")

            max_weight = max(
                ((idx, _weight_or_neg_inf(weight)) for idx, weight in enumerate(weights)),
                key=lambda item: item[1],
            )
            parts.append(f"mean contributor weights were {weight_text}")
            if max_weight[1] != float("-inf"):
                parts.append(f"the dominant contributor was C{max_weight[0] + 1}")

        trace = pg.get("trace") or {}
        medians = []
        for label, key in (
            ("s", "s_ci"),
            ("d", "d_ci"),
            ("r_in", "r_in_ci"),
            ("rho", "rho_ci"),
            ("delta", "delta_ci"),
        ):
            ci = trace.get(key) or {}
            q50 = ci.get("q50") if isinstance(ci, dict) else None
            if _coerce_float(q50) is not None:
                medians.append(f"{label}={_fmt_num(q50)}")
        if medians:
            parts.append("MCMC median parameters were " + ", ".join(medians))

        posterior_genotypes = pg.get("posterior_genotypes") or {}
        if isinstance(posterior_genotypes, dict) and posterior_genotypes:
            parts.append(f"posterior genotype calls were produced for {len(posterior_genotypes)} loci")

        inclusion_mean = _mean_posterior_inclusion(pg)
        if inclusion_mean is not None:
            parts.append(f"mean posterior inclusion was {_fmt_pct(inclusion_mean, scale=100.0)}")

        if parts:
            conclusion.append("Enhanced PG/MCMC summary: " + "; ".join(parts) + ".")
    else:
        conclusion.append("Enhanced PG/MCMC summary was not available in this analysis.")

    best_rows = _grid_best_rows(results.get("grid_pg"))
    if best_rows:
        summary_terms = []
        for key in ("rho", "d", "r_in", "delta", "posterior"):
            values = [_coerce_float(row.get(key)) for row in best_rows]
            usable = [value for value in values if value is not None]
            if usable:
                summary_terms.append(f"median {key}={_fmt_num(median(usable))}")
        text = f"Grid PG returned best-state summaries for {len(best_rows)} loci"
        if summary_terms:
            text += " with " + ", ".join(summary_terms)
        conclusion.append(text + ".")
    else:
        grid_error = results.get("grid_pg_error")
        if grid_error:
            conclusion.append(f"Grid PG was requested but did not complete: {grid_error}.")
        else:
            conclusion.append("Grid PG summary was not available in this analysis.")

    case_direction = case_conclusion.get("direction") if isinstance(case_conclusion, dict) else None
    if case_direction == "inclusion_supported":
        direction = "prosecution"
    elif case_direction == "exclusion_supported":
        direction = "defense"
    elif case_direction in {"descriptive_only", "non_independent_reference", "unavailable"}:
        direction = "neutral"
    else:
        direction = _lr_direction(lr)
    if direction == "prosecution":
        conclusion.append(
            "Overall opinion: the reported likelihood-ratio direction and the probabilistic "
            "genotyping summaries are more consistent with the prosecution hypothesis than the "
            "defense hypothesis under the current model settings."
        )
    elif direction == "defense":
        conclusion.append(
            "Overall opinion: the reported likelihood-ratio direction favors the defense "
            "hypothesis under the current model settings, and the probabilistic-genotyping "
            "summaries should be interpreted in that context."
        )
    else:
        conclusion.append(
            "Overall opinion: the combined outputs are limited or neutral, so the analysis "
            "should be treated as non-directional under the current model settings."
        )

    return conclusion


def _convergence_verdict(pg: dict[str, Any]) -> str:
    if not pg.get("enabled"):
        return "N/A"
    conv = pg.get("convergence") or {}
    verdict = conv.get("converged")
    if verdict is True:
        return "Yes"
    if verdict is False:
        return "No (increase iterations/chains)"
    return "Single chain (R-hat unavailable)"


def _convergence_field(pg: dict[str, Any], key: str) -> str:
    if not pg.get("enabled"):
        return "N/A"
    value = (pg.get("convergence") or {}).get(key)
    return _fmt_num(value) if value is not None else "N/A"


def _analysis_parameter_rows(results: dict[str, Any]) -> list[list[str]]:
    params = results.get("analysis_parameters") or {}
    files = params.get("files") or {}
    basic = params.get("basic") or {}
    pg = params.get("enhanced_pg") or {}
    grid = params.get("grid_pg") or {}
    qc = results.get("qc_policy") or {}

    rows = [
        ["Application", params.get("application", APP_NAME)],
        ["Mixture input file", files.get("mixture_file") or "N/A"],
        [
            "Reference input file",
            files.get("reference_file") or files.get("reference_source") or "N/A",
        ],
        [
            "Frequency input file",
            files.get("frequency_file") or files.get("frequency_source") or "N/A",
        ],
        ["Theta", _fmt_num(basic.get("theta"))],
        ["Defense hypothesis", basic.get("defense_hypothesis") or "N/A"],
        ["UAF database size", basic.get("uaf_db_size") if basic.get("uaf_db_size") is not None else "N/A"],
        ["Fragment model", basic.get("frag_mode") or "N/A"],
        ["Likelihood-ratio method", basic.get("lr_method") or results.get("lr_method") or "N/A"],
        ["Reference-specific LR available", _fmt_bool(basic.get("lr_reference_specific"))],
        ["Active likelihood ratio", _fmt_num(basic.get("lr_active", results.get("reference_specific_lr", results.get("lr", results.get("likelihood_ratio")))))],
        ["Deterministic LR proxy", _fmt_num(basic.get("lr_proxy", results.get("lr_proxy")))],
        ["Enhanced PG executed", _fmt_bool(pg.get("enabled"))],
        ["Enhanced PG K mode", pg.get("K_mode") if pg.get("enabled") else "N/A"],
        ["Enhanced PG requested K", pg.get("K") if pg.get("enabled") else "N/A"],
        ["Enhanced PG selected K", pg.get("selected_K") if pg.get("enabled") else "N/A"],
        ["Enhanced PG LR", _fmt_num(pg.get("pg_lr")) if pg.get("enabled") else "N/A"],
        ["Enhanced PG LR loci used", pg.get("pg_lr_loci_used") if pg.get("enabled") else "N/A"],
        ["Enhanced PG iterations", pg.get("iterations") if pg.get("enabled") else "N/A"],
        ["Enhanced PG burn-in", pg.get("burn_in") if pg.get("enabled") else "N/A"],
        ["Enhanced PG thin", pg.get("thin") if pg.get("enabled") else "N/A"],
        ["Enhanced PG seed", pg.get("seed") if pg.get("enabled") else "N/A"],
        ["Enhanced PG chains", pg.get("chains") if pg.get("enabled") else "N/A"],
        ["MCMC converged", _convergence_verdict(pg)],
        ["MCMC max R-hat", _convergence_field(pg, "max_rhat")],
        ["MCMC min ESS", _convergence_field(pg, "min_ess")],
        ["Grid PG executed", _fmt_bool(grid.get("enabled"))],
        ["Grid PG adaptively refined", _fmt_bool(grid.get("refined")) if grid.get("enabled") else "N/A"],
        ["Grid PG kappa", _fmt_num(grid.get("kappa")) if grid.get("enabled") else "N/A"],
        ["Grid rho grid", _fmt_list(grid.get("rho_grid")) if grid.get("enabled") else "N/A"],
        ["Grid d grid", _fmt_list(grid.get("d_grid")) if grid.get("enabled") else "N/A"],
        ["Grid r_in grid", _fmt_list(grid.get("r_in_grid")) if grid.get("enabled") else "N/A"],
        ["Grid delta grid", _fmt_list(grid.get("delta_grid")) if grid.get("enabled") else "N/A"],
        [
            "Grid points per locus",
            grid.get("grid_points_per_locus") if grid.get("enabled") else "N/A",
        ],
        [
            "QC rows retained",
            f"summary={qc.get('summary_rows', 'N/A')}, pg={qc.get('pg_rows', 'N/A')} of raw={qc.get('raw_rows', 'N/A')}",
        ],
    ]

    model_selection = pg.get("model_selection") or {}
    candidates = model_selection.get("candidates") if isinstance(model_selection, dict) else None
    if pg.get("enabled") and isinstance(candidates, list) and candidates:
        summary = "; ".join(
            f"K={candidate.get('K')}: status={candidate.get('status', 'ok')}, bic_proxy={_fmt_num(candidate.get('bic_proxy'))}"
            for candidate in candidates
        )
        rows.append(["Enhanced PG model selection", summary])
        if model_selection.get("candidate_Ks"):
            rows.append(["Enhanced PG auto-K candidates", _fmt_list(model_selection.get("candidate_Ks"))])
        if model_selection.get("candidate_source"):
            rows.append(["Enhanced PG auto-K source", model_selection.get("candidate_source")])

    return rows


def _advanced_interpretation_blocks(
    results: dict[str, Any],
    styles,
    make_table_fn,
    paragraph_cls,
    spacer_cls,
    long_table_cls,
    table_style_cls,
    colors,
    mm,
) -> list:
    """Build the 'Advanced Mixture Interpretation' report flowables."""
    advanced = results.get("advanced_interpretation")
    if not isinstance(advanced, dict) or not advanced.get("available"):
        return []

    blocks: list = [paragraph_cls("Advanced Mixture Interpretation", styles["SectionTitle"])]

    for point in advanced.get("headline") or []:
        if point:
            blocks.append(paragraph_cls(escape(str(point)), styles["BodyCompact"]))

    noc = advanced.get("number_of_contributors") or {}
    proportions = advanced.get("mixture_proportions") or {}
    complexity = advanced.get("complexity") or {}
    degradation = advanced.get("degradation") or {}
    spread = proportions.get("spread") or {}

    metric_rows = [
        ["Estimated minimum contributors (MAC)", _fmt_num(noc.get("estimated_min_contributors"))],
        ["Maximum alleles at a single locus", _fmt_num(noc.get("max_alleles_at_a_locus"))],
        ["NOC confidence", noc.get("confidence") or "N/A"],
        ["Total allele count", _fmt_num(noc.get("total_allele_count"))],
        ["Mean alleles per locus", _fmt_num(noc.get("mean_alleles_per_locus"))],
        ["Mixture ratio (major:minor)", proportions.get("ratio_display") or "N/A"],
        ["Minor contributor proportion", _fmt_pct(proportions.get("minor_proportion"), scale=100.0)],
        ["Minor proportion spread (5/50/95%)",
         f"{_fmt_pct(spread.get('q05'), 100.0)} / {_fmt_pct(spread.get('q50'), 100.0)} / {_fmt_pct(spread.get('q95'), 100.0)}"],
        ["Mixture complexity", complexity.get("complexity_label") or "N/A"],
        ["Complexity index (0-1)", _fmt_num(complexity.get("complexity_index"))],
        ["Multi-allelic loci fraction", _fmt_pct(complexity.get("multi_allelic_fraction"), scale=100.0)],
        ["Mean expected heterozygosity", _fmt_num(complexity.get("mean_expected_heterozygosity"))],
        ["Combined probability of exclusion (RMNE)", _fmt_num(complexity.get("combined_probability_of_exclusion"))],
    ]
    if isinstance(degradation, dict) and degradation.get("available"):
        metric_rows.extend(
            [
                ["Degradation level", degradation.get("degradation_level") or "N/A"],
                ["Degradation slope (log-cov/bp)", _fmt_num(degradation.get("slope"))],
                ["Size-coverage correlation", _fmt_num(degradation.get("correlation"))],
                ["Signal retention per 100 bp", _fmt_pct(degradation.get("retention_per_100bp"), scale=100.0)],
            ]
        )

    blocks.append(
        make_table_fn(
            ["Interpretation Metric", "Value"],
            metric_rows,
            long_table_cls,
            table_style_cls,
            colors,
            col_widths=[88 * mm, 80 * mm],
        )
    )
    blocks.append(spacer_cls(1, 8))

    diagnostics = (advanced.get("locus_diagnostics") or {}).get("rows") or []
    diag_rows = []
    for row in diagnostics:
        if not isinstance(row, dict):
            continue
        flags = row.get("flags") or []
        diag_rows.append(
            [
                row.get("Locus", "N/A"),
                _fmt_num(row.get("alleles")),
                _fmt_num(row.get("total_coverage")),
                _fmt_pct(row.get("peak_height_ratio"), scale=100.0) if row.get("peak_height_ratio") is not None else "N/A",
                _fmt_pct(row.get("max_back_stutter_ratio"), scale=100.0) if row.get("max_back_stutter_ratio") is not None else "N/A",
                ", ".join(str(f).replace("_", " ") for f in flags) if flags else "ok",
            ]
        )
    if diag_rows:
        blocks.append(paragraph_cls("Per-Locus Quality Diagnostics", styles["SectionTitle"]))
        blocks.append(
            make_table_fn(
                ["Locus", "Alleles", "Total Cov.", "Peak Height Ratio", "Max Stutter", "Flags"],
                diag_rows,
                long_table_cls,
                table_style_cls,
                colors,
                col_widths=[26 * mm, 18 * mm, 24 * mm, 32 * mm, 24 * mm, 44 * mm],
            )
        )
        blocks.append(spacer_cls(1, 8))

    return blocks


def _method_basis_text() -> str:
    return (
        "Interpretation, probabilistic genotyping, likelihood-ratio reporting, and quality "
        "framework references for this report were organized with reference to SWGDAM "
        "interpretation guidance [R1], probabilistic-genotyping use guidance [R2], "
        "likelihood-ratio reporting guidance [R3], probabilistic-genotyping validation "
        "guidance [R4], and current quality-assurance guidance [R5]."
    )


def _limitations_text() -> list[str]:
    return [
        "This report summarizes the uploaded evidence and the parameter settings recorded for the analyzed run.",
        "Results are conditional on the uploaded files, the selected hypotheses, and the probabilistic-genotyping settings documented in the parameter table.",
        "Before filing this report in court, the laboratory should confirm case identifiers, analyst and reviewer signatures, and validation status under applicable SOPs and accreditation requirements.",
    ]


def _png_bytes_to_image(png_bytes: bytes, image_cls, mm, width_mm: float, height_mm: float):
    buf = io.BytesIO(png_bytes)
    buf.seek(0)
    return image_cls(buf, width=width_mm * mm, height=height_mm * mm)


def _build_r_plot_image(kind: str, data: dict[str, Any], image_cls, mm, width_mm: float, height_mm: float, dpi: int = 180):
    png_bytes = render_plot_png(
        kind,
        data,
        width_px=pixels_for_mm(width_mm, dpi=dpi),
        height_px=pixels_for_mm(height_mm, dpi=dpi),
        dpi=dpi,
    )
    return _png_bytes_to_image(png_bytes, image_cls, mm, width_mm=width_mm, height_mm=height_mm)


def _build_contributor_ratio_image(results: dict[str, Any], image_cls, mm):
    proportions = results.get("contributor_proportions")
    if not isinstance(proportions, dict) or not proportions:
        return None

    items = []
    for label, value in proportions.items():
        weight = _coerce_float(value)
        if weight is None:
            continue
        items.append({"label": str(label), "value": weight})

    if not items:
        return None

    return _build_r_plot_image(
        "contributor_ratio",
        {"segments": items, "ratio_label": _ratio_display(results)},
        image_cls,
        mm,
        width_mm=170,
        height_mm=42,
    )


def _build_locus_coverage_image(results: dict[str, Any], image_cls, mm):
    locus_summary = results.get("locus_summary") or []
    rows = []
    for row in locus_summary:
        if not isinstance(row, dict):
            continue
        coverage = _coerce_float(row.get("total_coverage"))
        if coverage is None:
            continue
        rows.append(
            {
                "locus": str(row.get("locus", row.get("name", "N/A"))),
                "total_coverage": coverage,
            }
        )

    if not rows:
        return None

    return _build_r_plot_image(
        "locus_coverage",
        {"rows": rows},
        image_cls,
        mm,
        width_mm=170,
        height_mm=70,
    )


def _build_mixture_curve_image(results: dict[str, Any], image_cls, mm):
    series = results.get("mixture", {}).get("curve") or []
    rows = []
    for row in series:
        if not isinstance(row, dict):
            continue
        max_prop = _coerce_float(row.get("MaxProp"))
        if max_prop is None:
            continue
        rows.append({"Locus": str(row.get("Locus", "N/A")), "MaxProp": max_prop})

    if not rows:
        return None

    return _build_r_plot_image(
        "mixture_curve",
        {"series": rows},
        image_cls,
        mm,
        width_mm=170,
        height_mm=66,
    )


def _build_pg_posterior_image(results: dict[str, Any], image_cls, mm):
    samples = (results.get("pg_enhanced") or {}).get("posterior_samples") or {}
    panels = [
        ("s", "Scale (s)"),
        ("d", "Dropout (d)"),
        ("r_in", "Drop-in (r_in)"),
        ("rho", "Stutter (rho)"),
        ("delta", "Degradation (delta)"),
        ("kappa", "Gamma shape (kappa)"),
        ("beta_cov", "Dropout coverage slope"),
        ("beta_len", "Dropout length slope"),
    ]
    available = [
        {"key": key, "title": title, "values": samples.get(key) or []}
        for key, title in panels
        if samples.get(key)
    ]
    if not available:
        return None

    height_mm = 148 if len(available) > 6 else 104
    return _build_r_plot_image(
        "pg_posterior_panels",
        {"panels": available},
        image_cls,
        mm,
        width_mm=170,
        height_mm=height_mm,
    )


def _build_coverage_fit_image(results: dict[str, Any], image_cls, mm):
    rows = _coverage_fit_rows(results)
    if not rows:
        return None

    prepared_rows = []
    for row in rows:
        if not isinstance(row, dict):
            continue
        obs = _coerce_float(row.get("ObservedCoverage"))
        exp = _coerce_float(row.get("ExpectedCoverage"))
        dp = _coerce_float(row.get("DropoutProb"))
        if obs is None or exp is None:
            continue
        prepared_rows.append(
            {
                "ObservedCoverage": obs,
                "ExpectedCoverage": exp,
                "DropoutProb": dp if dp is not None else 0.0,
            }
        )

    if not prepared_rows:
        return None

    return _build_r_plot_image(
        "coverage_fit_scatter",
        {"records": prepared_rows},
        image_cls,
        mm,
        width_mm=170,
        height_mm=82,
    )


def _build_dropout_curve_image(results: dict[str, Any], image_cls, mm):
    rows = _coverage_fit_rows(results)
    if not rows:
        return None

    prepared_rows = []
    for row in rows:
        if not isinstance(row, dict):
            continue
        exp = _coerce_float(row.get("ExpectedCoverage"))
        drop = _coerce_float(row.get("DropoutProb"))
        frag = _coerce_float(row.get("FragmentLength"))
        if exp is None or drop is None or exp <= 0:
            continue
        prepared_rows.append(
            {
                "ExpectedCoverage": exp,
                "DropoutProb": drop,
                "FragmentLength": frag if frag is not None else 0.0,
            }
        )

    if not prepared_rows:
        return None

    return _build_r_plot_image(
        "dropout_curve",
        {"records": prepared_rows},
        image_cls,
        mm,
        width_mm=170,
        height_mm=78,
    )


def _build_locus_lr_image(results: dict[str, Any], image_cls, mm):
    rows = _locus_lr_rows(results)
    if not rows:
        return None

    prepared_rows = []
    for row in rows:
        if not isinstance(row, dict):
            continue
        prepared_rows.append(
            {
                "Locus": str(row.get("Locus", "N/A")),
                "log10_lr": _coerce_float(row.get("log10_lr")) or 0.0,
            }
        )

    if not prepared_rows:
        return None

    return _build_r_plot_image(
        "locus_lr_contributions",
        {"rows": prepared_rows},
        image_cls,
        mm,
        width_mm=170,
        height_mm=72,
    )


def _report_figures(results: dict[str, Any], image_cls, mm) -> list[tuple[str, str, Any]]:
    figures = []

    ratio_image = _build_contributor_ratio_image(results, image_cls, mm)
    if ratio_image is not None:
        figures.append(
            (
                "Figure 1. Estimated contributor ratio from mixture proportions.",
                f"Major:minor estimate = {_ratio_display(results)}; estimated proportions = {_ratio_proportion_display(results)}.",
                ratio_image,
            )
        )

    coverage_image = _build_locus_coverage_image(results, image_cls, mm)
    if coverage_image is not None:
        figures.append(
            (
                f"Figure {len(figures) + 1}. Locus coverage profile across analyzed loci.",
                "Bars show total observed coverage per locus from the uploaded mixture table.",
                coverage_image,
            )
        )

    curve_image = _build_mixture_curve_image(results, image_cls, mm)
    if curve_image is not None:
        figures.append(
            (
                f"Figure {len(figures) + 1}. Mixture major proportion curve.",
                "Points show the maximum observed locus proportion for each analyzed locus.",
                curve_image,
            )
        )

    pg_image = _build_pg_posterior_image(results, image_cls, mm)
    if pg_image is not None:
        figures.append(
            (
                f"Figure {len(figures) + 1}. Enhanced PG posterior parameter distributions.",
                "Histograms summarize posterior samples for scale, dropout, drop-in, stutter, and degradation parameters.",
                pg_image,
            )
        )

    coverage_fit_image = _build_coverage_fit_image(results, image_cls, mm)
    if coverage_fit_image is not None:
        figures.append(
            (
                f"Figure {len(figures) + 1}. Gamma coverage fit.",
                "Observed allele coverages are compared with posterior mean expected coverage under the Bayesian NGS PG model.",
                coverage_fit_image,
            )
        )

    dropout_curve_image = _build_dropout_curve_image(results, image_cls, mm)
    if dropout_curve_image is not None:
        figures.append(
            (
                f"Figure {len(figures) + 1}. Logistic dropout curve.",
                "Points summarize allele-level dropout probabilities versus posterior mean expected coverage, colored by fragment length.",
                dropout_curve_image,
            )
        )

    locus_lr_image = _build_locus_lr_image(results, image_cls, mm)
    if locus_lr_image is not None:
        figures.append(
            (
                f"Figure {len(figures) + 1}. Per-locus Bayesian LR contributions.",
                "Bars show locus-wise log10 contributions to the combined probabilistic-genotyping likelihood ratio.",
                locus_lr_image,
            )
        )

    return figures


def _build_logo(image_cls, drawing_cls, circle_cls, line_cls, rect_cls, string_cls, colors, mm):
    if LOGO_PATH.exists():
        return image_cls(str(LOGO_PATH), width=42 * mm, height=28 * mm)
    drawing = drawing_cls(86, 42)
    drawing.add(rect_cls(0, 0, 30, 30, fillColor=colors.HexColor(BRAND_COLORS["primary"]), strokeColor=colors.HexColor(BRAND_COLORS["primary"]), rx=6, ry=6))
    drawing.add(circle_cls(8, 15, 2.3, fillColor=colors.white, strokeColor=colors.white))
    drawing.add(circle_cls(22, 15, 2.3, fillColor=colors.white, strokeColor=colors.white))
    drawing.add(line_cls(8, 7, 22, 23, strokeColor=colors.white, strokeWidth=2.2))
    drawing.add(line_cls(8, 23, 22, 7, strokeColor=colors.white, strokeWidth=2.2))
    drawing.add(string_cls(38, 20, APP_NAME, fontName="Helvetica-Bold", fontSize=12, fillColor=colors.HexColor(BRAND_COLORS["dark"])))
    drawing.add(string_cls(38, 7, "Formal reporting layout", fontName="Helvetica", fontSize=8.5, fillColor=colors.HexColor(BRAND_COLORS["muted"])))
    return drawing


def _draw_page_frame(canvas, doc):
    from reportlab.lib import colors
    from reportlab.lib.units import mm

    canvas.saveState()
    page_width, _ = doc.pagesize
    canvas.setStrokeColor(colors.HexColor(BRAND_COLORS["border"]))
    canvas.setLineWidth(0.6)
    canvas.line(doc.leftMargin, 15 * mm, page_width - doc.rightMargin, 15 * mm)
    canvas.setFont("Helvetica", 8)
    canvas.setFillColor(colors.HexColor(BRAND_COLORS["muted"]))
    canvas.drawString(doc.leftMargin, 10.5 * mm, APP_NAME)
    canvas.drawRightString(page_width - doc.rightMargin, 10.5 * mm, f"Page {canvas.getPageNumber()}")
    canvas.restoreState()


def generate_report(results: dict):
    from reportlab.graphics.shapes import Circle, Drawing, Line, Rect, String
    from reportlab.lib import colors
    from reportlab.lib.enums import TA_CENTER
    from reportlab.lib.pagesizes import A4
    from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
    from reportlab.lib.units import mm
    from reportlab.platypus import (
        HRFlowable,
        Image,
        KeepTogether,
        LongTable,
        PageBreak,
        Paragraph,
        SimpleDocTemplate,
        Spacer,
        Table,
        TableStyle,
    )

    buf = io.BytesIO()
    doc = SimpleDocTemplate(
        buf,
        pagesize=A4,
        leftMargin=16 * mm,
        rightMargin=16 * mm,
        topMargin=16 * mm,
        bottomMargin=18 * mm,
        title=REPORT_TITLE,
        author=APP_NAME,
    )

    styles = getSampleStyleSheet()
    styles.add(
        ParagraphStyle(
            name="ReportTitle",
            parent=styles["Title"],
            fontName="Helvetica-Bold",
            fontSize=18,
            leading=22,
            textColor=colors.HexColor(BRAND_COLORS["dark"]),
            alignment=TA_CENTER,
            spaceAfter=6,
        )
    )
    styles.add(
        ParagraphStyle(
            name="ReportSubtitle",
            parent=styles["BodyText"],
            fontName="Helvetica",
            fontSize=10,
            leading=13,
            textColor=colors.HexColor(BRAND_COLORS["muted"]),
            alignment=TA_CENTER,
            spaceAfter=4,
        )
    )
    styles.add(
        ParagraphStyle(
            name="SectionTitle",
            parent=styles["Heading2"],
            fontName="Helvetica-Bold",
            fontSize=12,
            leading=14,
            textColor=colors.HexColor(BRAND_COLORS["primary"]),
            spaceAfter=4,
            spaceBefore=8,
        )
    )
    styles.add(
        ParagraphStyle(
            name="BodyCompact",
            parent=styles["BodyText"],
            fontName="Helvetica",
            fontSize=9,
            leading=12,
            textColor=colors.HexColor(BRAND_COLORS["dark"]),
            spaceAfter=4,
        )
    )
    styles.add(
        ParagraphStyle(
            name="BodySmall",
            parent=styles["BodyText"],
            fontName="Helvetica",
            fontSize=8,
            leading=10,
            textColor=colors.HexColor(BRAND_COLORS["muted"]),
            spaceAfter=3,
        )
    )
    styles.add(
        ParagraphStyle(
            name="FigureCaption",
            parent=styles["BodyText"],
            fontName="Helvetica",
            fontSize=8.5,
            leading=11,
            textColor=colors.HexColor(BRAND_COLORS["muted"]),
            spaceBefore=3,
            spaceAfter=6,
        )
    )

    logo = _build_logo(Image, Drawing, Circle, Line, Rect, String, colors, mm)
    header_table = Table(
        [[logo]],
        colWidths=[doc.width],
    )
    header_table.setStyle(
        TableStyle(
            [
                ("BOX", (0, 0), (-1, -1), 0.6, colors.HexColor(BRAND_COLORS["border"])),
                ("BACKGROUND", (0, 0), (-1, -1), colors.HexColor("#F7FAFC")),
                ("LEFTPADDING", (0, 0), (-1, -1), 8),
                ("RIGHTPADDING", (0, 0), (-1, -1), 8),
                ("TOPPADDING", (0, 0), (-1, -1), 8),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 8),
            ]
        )
    )

    summary_rows = [
        ["Report type", REPORT_TITLE],
        ["Report generated", datetime.now().strftime("%Y-%m-%d %H:%M:%S")],
        ["Contributors", results.get("contributors", results.get("mixture", {}).get("contributors", "N/A"))],
        ["Contributor ratio (major:minor)", _ratio_display(results)],
        ["Estimated mixture proportions", _ratio_proportion_display(results)],
        ["Loci analyzed", results.get("num_loci", results.get("mixture", {}).get("num_loci", "N/A"))],
        ["Likelihood ratio", _fmt_num(results.get("lr", results.get("likelihood_ratio")))],
        ["Likelihood-ratio method", results.get("lr_method", "N/A")],
        ["Reference-specific LR available", _fmt_bool(results.get("lr_reference_specific"))],
        ["Deterministic LR proxy", _fmt_num(results.get("lr_proxy"))],
        ["Random match probability", _fmt_num(results.get("rmp", results.get("random_match_probability")))],
        ["CPI", _fmt_num(results.get("cpi", results.get("CPI")))],
        ["Frequency source", (results.get("pg_enhanced") or {}).get("freq_source", results.get("freq_source", "N/A"))],
    ]
    summary_table = Table(summary_rows, colWidths=[52 * mm, 116 * mm])
    summary_table.setStyle(
        TableStyle(
            [
                ("BACKGROUND", (0, 0), (0, -1), colors.HexColor("#EEF4FB")),
                ("GRID", (0, 0), (-1, -1), 0.25, colors.HexColor(BRAND_COLORS["border"])),
                ("FONTNAME", (0, 0), (0, -1), "Helvetica-Bold"),
                ("FONTSIZE", (0, 0), (-1, -1), 9),
                ("LEADING", (0, 0), (-1, -1), 11),
                ("VALIGN", (0, 0), (-1, -1), "TOP"),
                ("LEFTPADDING", (0, 0), (-1, -1), 5),
                ("RIGHTPADDING", (0, 0), (-1, -1), 5),
                ("TOPPADDING", (0, 0), (-1, -1), 4),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 4),
            ]
        )
    )

    story = [
        header_table,
        Spacer(1, 10),
        Paragraph(REPORT_TITLE, styles["ReportTitle"]),
        Paragraph(
            "Structured analytical summary for disclosure, review, and courtroom presentation.",
            styles["ReportSubtitle"],
        ),
        Paragraph(COURT_NOTE, styles["BodySmall"]),
        HRFlowable(width="100%", color=colors.HexColor(BRAND_COLORS["border"]), thickness=0.8),
        Spacer(1, 6),
        Paragraph("Executive Summary", styles["SectionTitle"]),
        summary_table,
        Spacer(1, 8),
        Paragraph("Opinion and Interpretation", styles["SectionTitle"]),
    ]

    for paragraph in _integrated_conclusion(results):
        story.append(Paragraph(escape(paragraph), styles["BodyCompact"]))

    story.extend(
        _advanced_interpretation_blocks(
            results,
            styles,
            _make_table,
            Paragraph,
            Spacer,
            LongTable,
            TableStyle,
            colors,
            mm,
        )
    )

    case_metadata = results.get("case_metadata") or {}
    if isinstance(case_metadata, dict):
        case_rows = [
            [str(key), str(value)]
            for key, value in case_metadata.items()
            if value is not None and str(value).strip()
        ]
        if case_rows:
            story.extend(
                [
                    Paragraph("Case Information", styles["SectionTitle"]),
                    _make_table(
                        ["Field", "Value"],
                        case_rows,
                        LongTable,
                        TableStyle,
                        colors,
                        col_widths=[56 * mm, 112 * mm],
                    ),
                ]
            )

    story.extend(
        [
            Paragraph("Methodological Basis", styles["SectionTitle"]),
            Paragraph(escape(_method_basis_text()), styles["BodyCompact"]),
            Paragraph("Analysis Parameters Used", styles["SectionTitle"]),
            _make_table(
                ["Parameter", "Value"],
                _analysis_parameter_rows(results),
                LongTable,
                TableStyle,
                colors,
                col_widths=[56 * mm, 112 * mm],
            ),
        ]
    )

    locus_summary = results.get("locus_summary") or []
    if isinstance(locus_summary, list) and locus_summary:
        locus_rows = []
        for row in locus_summary:
            if not isinstance(row, dict):
                continue
            locus_rows.append(
                [
                    row.get("locus", row.get("name", "N/A")),
                    ", ".join(str(value) for value in (row.get("alleles") or [])) or "N/A",
                    _fmt_num(row.get("total_coverage")),
                    _fmt_num(row.get("max_coverage")),
                    _fmt_num(row.get("mean_coverage")),
                ]
            )
        if locus_rows:
            story.extend(
                [
                    Paragraph("Locus Summary", styles["SectionTitle"]),
                    _make_table(
                        ["Locus", "Alleles", "Total Coverage", "Max Coverage", "Mean Coverage"],
                        locus_rows,
                        LongTable,
                        TableStyle,
                        colors,
                        col_widths=[26 * mm, 68 * mm, 26 * mm, 22 * mm, 22 * mm],
                    ),
                ]
            )

    figures = _report_figures(results, Image, mm)
    if figures:
        story.append(PageBreak())
        story.append(Paragraph("Figures", styles["SectionTitle"]))
        for title, caption, image in figures:
            story.append(
                KeepTogether(
                    [
                        Paragraph(escape(title), styles["BodyCompact"]),
                        image,
                        Paragraph(escape(caption), styles["FigureCaption"]),
                    ]
                )
            )

    contributor_stats = _contributor_stats(results)
    pg = results.get("pg_enhanced") or {}
    if isinstance(pg, dict) and pg:
        story.append(PageBreak())
        story.append(Paragraph("Enhanced PG / MCMC Results", styles["SectionTitle"]))

        if contributor_stats:
            story.append(
                _make_table(
                    ["Contributor", "Mean Weight", "Mean Weight (%)", "5%", "50%", "95%", "Ratio"],
                    [
                        [
                            row.get("contributor", "N/A"),
                            _fmt_num(row.get("mean_weight")),
                            f"{_coerce_float(row.get('mean_percent')):.2f}%" if _coerce_float(row.get("mean_percent")) is not None else "N/A",
                            _fmt_num(row.get("q05")),
                            _fmt_num(row.get("q50")),
                            _fmt_num(row.get("q95")),
                            _fmt_num(row.get("ratio_to_smallest")),
                        ]
                        for row in contributor_stats
                    ],
                    Table,
                    TableStyle,
                    colors,
                    col_widths=[24 * mm, 28 * mm, 28 * mm, 18 * mm, 18 * mm, 18 * mm, 18 * mm],
                )
            )
            story.append(Spacer(1, 8))
        else:
            weights = pg.get("weights_mean") or []
            if isinstance(weights, list) and weights:
                weight_rows = [
                    [f"C{i + 1}", _fmt_num(weight), _fmt_pct(weight, scale=100.0)]
                    for i, weight in enumerate(weights)
                ]
                story.append(
                    _make_table(
                        ["Contributor", "Mean Weight", "Mean Weight (%)"],
                        weight_rows,
                        Table,
                        TableStyle,
                        colors,
                        col_widths=[32 * mm, 42 * mm, 42 * mm],
                    )
                )
                story.append(Spacer(1, 8))

        trace = pg.get("trace") or {}
        param_rows = []
        for label, key in (
            ("Scale (s)", "s_ci"),
            ("Dropout (d)", "d_ci"),
            ("Drop-in (r_in)", "r_in_ci"),
            ("Stutter (rho)", "rho_ci"),
            ("Degradation (delta)", "delta_ci"),
            ("Gamma shape (kappa)", "kappa_ci"),
            ("Dropout slope beta_cov", "beta_cov_ci"),
            ("Dropout slope beta_len", "beta_len_ci"),
            ("Posterior log-likelihood", "loglik_ci"),
        ):
            ci = trace.get(key) or {}
            if isinstance(ci, dict):
                param_rows.append([label, _fmt_num(ci.get("q50")), _fmt_num(ci.get("q05")), _fmt_num(ci.get("q95"))])
        if param_rows:
            story.append(
                _make_table(
                    ["Parameter", "Median", "5%", "95%"],
                    param_rows,
                    Table,
                    TableStyle,
                    colors,
                    col_widths=[46 * mm, 28 * mm, 28 * mm, 28 * mm],
                )
            )
            story.append(Spacer(1, 8))

        advanced_rows = []
        bayesian_stats = results.get("bayesian_model_stats") or pg.get("bayesian_model_stats") or {}
        gamma_stats = results.get("gamma_model_stats") or pg.get("gamma_model_stats") or {}
        dropout_stats = results.get("dropout_model_stats") or pg.get("dropout_model_stats") or {}
        population_stats = results.get("population_model_stats") or pg.get("population_model_stats") or {}
        if bayesian_stats:
            advanced_rows.extend(
                [
                    ["Framework", bayesian_stats.get("framework", "N/A")],
                    ["Likelihood model", bayesian_stats.get("likelihood_model", "N/A")],
                    ["Coverage RMSE", _fmt_num(bayesian_stats.get("coverage_rmse"))],
                    ["Coverage correlation", _fmt_num(bayesian_stats.get("coverage_correlation"))],
                    ["Retained draws", bayesian_stats.get("retained_draws", "N/A")],
                ]
            )
        if gamma_stats:
            advanced_rows.extend(
                [
                    ["Gamma model", gamma_stats.get("model", "N/A")],
                    ["Mean kappa", _fmt_num(gamma_stats.get("kappa_mean"))],
                    ["Mean overdispersion", _fmt_num(gamma_stats.get("overdispersion_mean"))],
                ]
            )
        if dropout_stats:
            advanced_rows.extend(
                [
                    ["Dropout model", dropout_stats.get("model", "N/A")],
                    ["Dropout formula", dropout_stats.get("formula", "N/A")],
                    ["Mean allele dropout", _fmt_num(dropout_stats.get("mean_allele_dropout_prob"))],
                ]
            )
        if population_stats:
            advanced_rows.extend(
                [
                    ["Population model", population_stats.get("model", "N/A")],
                    ["Theta", _fmt_num(population_stats.get("theta"))],
                    ["Mean suspect prior match", _fmt_num(population_stats.get("suspect_prior_match_mean"))],
                ]
            )
        if advanced_rows:
            story.append(
                _make_table(
                    ["Advanced PG Statistic", "Value"],
                    advanced_rows,
                    LongTable,
                    TableStyle,
                    colors,
                    col_widths=[56 * mm, 112 * mm],
                )
            )
            story.append(Spacer(1, 8))

        locus_fit_summary = pg.get("locus_fit_summary") or results.get("locus_fit_summary") or []
        if isinstance(locus_fit_summary, list) and locus_fit_summary:
            fit_rows = [
                [
                    row.get("Locus", "N/A"),
                    _fmt_num(row.get("ObservedTotal")),
                    _fmt_num(row.get("ExpectedTotal")),
                    _fmt_num(row.get("RMSE")),
                    _fmt_pct(row.get("MeanDropoutProb"), scale=100.0),
                ]
                for row in locus_fit_summary
                if isinstance(row, dict)
            ]
            if fit_rows:
                story.append(
                    _make_table(
                        ["Locus", "Observed Total", "Expected Total", "Fit RMSE", "Mean Dropout"],
                        fit_rows,
                        LongTable,
                        TableStyle,
                        colors,
                        col_widths=[30 * mm, 32 * mm, 32 * mm, 28 * mm, 28 * mm],
                    )
                )
                story.append(Spacer(1, 8))

        posterior_genotypes = pg.get("posterior_genotypes") or {}
        if isinstance(posterior_genotypes, dict) and posterior_genotypes:
            genotype_rows = []
            for locus in sorted(posterior_genotypes):
                alleles = posterior_genotypes.get(locus) or []
                genotype_rows.append(
                    [
                        locus,
                        alleles[0] if len(alleles) > 0 else "N/A",
                        alleles[1] if len(alleles) > 1 else "N/A",
                    ]
                )
            story.append(
                _make_table(
                    ["Locus", "Allele 1", "Allele 2"],
                    genotype_rows,
                    LongTable,
                    TableStyle,
                    colors,
                    col_widths=[36 * mm, 50 * mm, 50 * mm],
                )
            )

    grid_best = _grid_best_rows(results.get("grid_pg"))
    if grid_best:
        story.append(Paragraph("Grid PG Best States", styles["SectionTitle"]))
        grid_rows = [
            [
                row.get("Locus", "N/A"),
                _fmt_num(row.get("rho")),
                _fmt_num(row.get("d")),
                _fmt_num(row.get("r_in")),
                _fmt_num(row.get("delta")),
                _fmt_num(row.get("loglik")),
                _fmt_num(row.get("posterior")),
            ]
            for row in sorted(grid_best, key=lambda row: str(row.get("Locus")))
        ]
        story.append(
            _make_table(
                ["Locus", "rho", "d", "r_in", "delta", "LogLik", "Posterior"],
                grid_rows,
                LongTable,
                TableStyle,
                colors,
                col_widths=[28 * mm, 18 * mm, 18 * mm, 18 * mm, 18 * mm, 28 * mm, 24 * mm],
            )
        )
    elif results.get("grid_pg_error"):
        story.append(Paragraph("Grid PG", styles["SectionTitle"]))
        story.append(
            Paragraph(
                escape(f"Grid PG failed: {results['grid_pg_error']}"),
                styles["BodyCompact"],
            )
        )

    deconv_rows = _deconvolution_rows(results)
    contributor_deconv_rows = _contributor_deconvolution_rows(results)
    deterministic_rows = _deterministic_deconvolution_rows(results)
    if contributor_deconv_rows or deconv_rows or deterministic_rows:
        story.append(PageBreak())
        story.append(Paragraph("Deconvolution Table", styles["SectionTitle"]))
        if deterministic_rows:
            decon = (results.get("deconvolution") or {}).get("deterministic") or {}
            story.append(
                Paragraph(
                    escape(
                        "Deterministic coverage-based contributor attribution "
                        f"(assumed minor proportion {_fmt_pct(decon.get('assumed_minor_proportion'), 100.0)})."
                    ),
                    styles["BodyCompact"],
                )
            )
            story.append(
                _make_table(
                    ["Locus", "Major Alleles", "Minor Alleles", "Minor Share", "Confidence", "Mixture Agreement"],
                    deterministic_rows,
                    LongTable,
                    TableStyle,
                    colors,
                    col_widths=[26 * mm, 40 * mm, 40 * mm, 22 * mm, 22 * mm, 26 * mm],
                )
            )
            story.append(Spacer(1, 8))
        if contributor_deconv_rows:
            contributor_labels = _contributor_labels(contributor_deconv_rows)

            story.append(
                Paragraph(
                    escape(
                        f"Contributor-specific genotype calls were summarized for "
                        f"{len(contributor_deconv_rows)} loci."
                    ),
                    styles["BodyCompact"],
                )
            )

            if contributor_stats:
                story.append(
                    _make_table(
                        ["Contributor", "Mean Weight", "Mean %", "5%", "50%", "95%", "Ratio"],
                        [
                            [
                                row.get("contributor", "N/A"),
                                _fmt_num(row.get("mean_weight")),
                                f"{_coerce_float(row.get('mean_percent')):.2f}%" if _coerce_float(row.get("mean_percent")) is not None else "N/A",
                                _fmt_num(row.get("q05")),
                                _fmt_num(row.get("q50")),
                                _fmt_num(row.get("q95")),
                                _fmt_num(row.get("ratio_to_smallest")),
                            ]
                            for row in contributor_stats
                        ],
                        Table,
                        TableStyle,
                        colors,
                        col_widths=[24 * mm, 24 * mm, 24 * mm, 18 * mm, 18 * mm, 18 * mm, 18 * mm],
                    )
                )
                story.append(Spacer(1, 8))

            locus_summary_rows = [
                [
                    row.get("Locus", "N/A"),
                    row.get("observed_alleles", "N/A"),
                    _fmt_num(row.get("total_coverage")),
                    _fmt_num(row.get("expected_total_coverage")),
                    _fmt_num(row.get("fit_rmse")),
                    _fmt_pct(row.get("mean_dropout_prob"), scale=100.0),
                ]
                for row in contributor_deconv_rows
            ]
            story.append(
                _make_table(
                    ["Locus", "Observed Alleles", "Total Cov.", "Expected Cov.", "Fit RMSE", "Mean Dropout"],
                    locus_summary_rows,
                    LongTable,
                    TableStyle,
                    colors,
                    col_widths=[24 * mm, 58 * mm, 20 * mm, 22 * mm, 20 * mm, 24 * mm],
                )
            )
            story.append(Spacer(1, 8))

            for idx, label in enumerate(contributor_labels, start=1):
                story.append(
                    Paragraph(
                        escape(f"Contributor genotype summary: {label}"),
                        styles["BodyCompact"],
                    )
                )
                contributor_table_rows = []
                for row in contributor_deconv_rows:
                    lookup = {
                        item.get("contributor"): item
                        for item in (row.get("contributors") or [])
                        if isinstance(item, dict)
                    }
                    item = lookup.get(label, {})
                    contributor_table_rows.append(
                        [
                            row.get("Locus", "N/A"),
                            item.get("allele1", "N/A"),
                            _fmt_pct(item.get("allele1_support"), scale=100.0),
                            item.get("allele2", "N/A"),
                            _fmt_pct(item.get("allele2_support"), scale=100.0),
                            _fmt_pct(item.get("posterior_prob"), scale=100.0),
                        ]
                    )

                story.append(
                    _make_table(
                        ["Locus", "Allele 1", "A1 Support", "Allele 2", "A2 Support", "Posterior"],
                        contributor_table_rows,
                        LongTable,
                        TableStyle,
                        colors,
                        col_widths=[28 * mm, 34 * mm, 26 * mm, 34 * mm, 26 * mm, 24 * mm],
                    )
                )
                if idx < len(contributor_labels) or deconv_rows:
                    story.append(Spacer(1, 8))

            if deconv_rows:
                story.append(Spacer(1, 10))

        if deconv_rows:
            story.append(
                Paragraph(
                    escape(
                        f"Observed allele ranking returned {len(deconv_rows)} allele rows across "
                        f"{len({row.get('Locus', 'N/A') for row in deconv_rows})} loci."
                    ),
                    styles["BodyCompact"],
                )
            )
            deconv_table_rows = [
                [
                    row.get("Locus", "N/A"),
                    row.get("Rank", "N/A"),
                    row.get("Allele", "N/A"),
                    _fmt_num(row.get("Coverage")),
                    _fmt_pct(row.get("Proportion"), scale=100.0),
                ]
                for row in deconv_rows
            ]
            story.append(
                _make_table(
                    ["Locus", "Rank", "Allele", "Coverage", "Within-Locus Proportion"],
                    deconv_table_rows,
                    LongTable,
                    TableStyle,
                    colors,
                    col_widths=[32 * mm, 16 * mm, 40 * mm, 34 * mm, 42 * mm],
                )
            )

    warnings = results.get("warnings") or []
    if isinstance(warnings, list) and warnings:
        story.append(Paragraph("Warnings", styles["SectionTitle"]))
        for warning in warnings:
            story.append(Paragraph(escape(str(warning)), styles["BodyCompact"]))

    story.append(Paragraph("Limitations and Review Notes", styles["SectionTitle"]))
    for paragraph in _limitations_text():
        story.append(Paragraph(escape(paragraph), styles["BodyCompact"]))

    story.append(Paragraph("References", styles["SectionTitle"]))
    for ref in METHOD_REFERENCES:
        story.append(
            Paragraph(
                (
                    f"<b>{escape(ref['id'])}</b> {escape(ref['title'])}. "
                    f"{escape(ref['date'])}. "
                    f"<font color='{BRAND_COLORS['primary']}'>{escape(ref['url'])}</font>"
                ),
                styles["BodySmall"],
            )
        )

    signature_rows = [
        ["Analyst", "__________________________________", "Date", "________________"],
        ["Technical Reviewer", "__________________________", "Date", "________________"],
        ["Case Identifier", "__________________________________", "Laboratory / Unit", "________________"],
    ]
    story.append(Paragraph("Certification and Sign-off", styles["SectionTitle"]))
    sign_table = Table(signature_rows, colWidths=[28 * mm, 60 * mm, 18 * mm, 44 * mm])
    sign_table.setStyle(
        TableStyle(
            [
                ("FONTNAME", (0, 0), (-1, -1), "Helvetica"),
                ("FONTSIZE", (0, 0), (-1, -1), 9),
                ("LEADING", (0, 0), (-1, -1), 11),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 10),
                ("TOPPADDING", (0, 0), (-1, -1), 6),
            ]
        )
    )
    story.append(sign_table)

    doc.build(story, onFirstPage=_draw_page_frame, onLaterPages=_draw_page_frame)
    buf.seek(0)
    return buf
