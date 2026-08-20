"""
Advanced forensic mixture-interpretation analytics for InferMix.

Author: Moses Kalule

This module adds deterministic, model-light interpretation layers that complement
the Rust-backed probabilistic genotyping engine:

- Number-of-contributors (NOC) estimation via Maximum Allele Count (MAC) plus a
  total-allele-count profile and a likelihood-style parsimony score.
- Descriptive mixture-proportion (Mx) estimation with per-locus support and a
  bootstrap-free percentile spread.
- Per-locus quality diagnostics: peak-height ratio (heterozygote balance),
  back-stutter ratio, allele load, and coverage balance.
- Degradation assessment via regression of log-coverage on fragment size.
- Mixture complexity / informativeness summaries, including expected
  heterozygosity and a combined probability of exclusion (CPE / RMNE) when
  allele frequencies are supplied.

Everything here is computed in pandas/NumPy so it runs without the compiled
backend; results are intentionally framed as descriptive proxies that support,
but do not replace, the probabilistic-genotyping LR.
"""
from __future__ import annotations

import math
from typing import Any, Dict, List, Optional

import numpy as np
import pandas as pd

__author__ = "Moses Kalule"


# Both the mixture-proportion estimator and the deterministic deconvolution are
# two-person models by construction: the former reads the minor component off
# 4-allele loci, and the latter compares each allele's coverage share against
# exactly four expected values (major het/hom, minor het/hom). Neither has a
# meaningful generalization to three or more contributors, so above this many
# contributors they decline to report rather than returning a confident-looking
# Major/Minor attribution. The probabilistic-genotyping engine handles any K and
# remains the correct route for those mixtures.
MAX_CONTRIBUTORS_FOR_TWO_PERSON_MODEL = 2


def _two_person_model_unavailable(estimated_contributors: int, what: str) -> Dict[str, Any]:
    return {
        "available": False,
        "reason": (
            f"{what} uses a two-person model and is not reported for an estimated "
            f"{estimated_contributors} contributors. Use the probabilistic-genotyping "
            "contributor weights instead."
        ),
        "estimated_min_contributors": int(estimated_contributors),
        "model_limit": MAX_CONTRIBUTORS_FOR_TWO_PERSON_MODEL,
    }


def _as_mixture_frame(mix_df: Any) -> pd.DataFrame:
    """
    Coerce input to a frame carrying the columns these estimators group on.

    Every public function in this module is callable on its own, so each has to
    validate its own input rather than relying on compute_advanced_interpretation()
    having checked first. Unusable input becomes an empty frame with the expected
    columns, which the existing "no data" paths already handle gracefully.
    """
    required = ("Locus", "Allele", "Coverage")
    if (
        not isinstance(mix_df, pd.DataFrame)
        or mix_df.empty
        or not set(required).issubset(mix_df.columns)
    ):
        return pd.DataFrame({name: pd.Series(dtype="object") for name in required})
    return mix_df


# ---------------------------------------------------------------------------
# Small numeric helpers
# ---------------------------------------------------------------------------

def _safe_float(value: Any) -> Optional[float]:
    try:
        num = float(value)
    except Exception:
        return None
    return num if math.isfinite(num) else None


def _allele_repeat_value(allele: Any) -> Optional[float]:
    """Parse an allele label into a numeric repeat value (e.g. '9.3' -> 9.3)."""
    if allele is None:
        return None
    text = str(allele).strip()
    if not text:
        return None
    try:
        return float(text)
    except ValueError:
        return None


def _percentiles(values: List[float]) -> Dict[str, Optional[float]]:
    usable = [v for v in (_safe_float(v) for v in values) if v is not None]
    if not usable:
        return {"q05": None, "q50": None, "q95": None, "mean": None, "n": 0}
    arr = np.asarray(usable, dtype=float)
    return {
        "q05": float(np.percentile(arr, 5)),
        "q50": float(np.percentile(arr, 50)),
        "q95": float(np.percentile(arr, 95)),
        "mean": float(np.mean(arr)),
        "n": int(arr.size),
    }


def _coverage_by_allele(group: pd.DataFrame) -> Dict[str, float]:
    """Sum coverage per allele within a locus group."""
    out: Dict[str, float] = {}
    for allele, cov in zip(group["Allele"].astype(str), group["Coverage"]):
        amount = _safe_float(cov) or 0.0
        out[allele] = out.get(allele, 0.0) + max(0.0, amount)
    return out


# ---------------------------------------------------------------------------
# Number of contributors
# ---------------------------------------------------------------------------

def estimate_number_of_contributors(mix_df: pd.DataFrame) -> Dict[str, Any]:
    """
    Estimate the minimum number of contributors using the Maximum Allele Count
    (MAC) rule and summarize the allele-count distribution across loci.
    """
    mix_df = _as_mixture_frame(mix_df)
    allele_counts: List[int] = []
    locus_allele_counts: Dict[str, int] = {}
    driving_loci: List[str] = []
    max_alleles = 0

    for locus, group in mix_df.groupby("Locus"):
        n_alleles = int(group["Allele"].astype(str).nunique())
        locus_allele_counts[str(locus)] = n_alleles
        allele_counts.append(n_alleles)
        if n_alleles > max_alleles:
            max_alleles = n_alleles
            driving_loci = [str(locus)]
        elif n_alleles == max_alleles and n_alleles > 0:
            driving_loci.append(str(locus))

    mac_noc = int(math.ceil(max_alleles / 2.0)) if max_alleles > 0 else 0

    # Distribution of allele counts (how many loci show k alleles).
    distribution: Dict[str, int] = {}
    for count in allele_counts:
        distribution[str(count)] = distribution.get(str(count), 0) + 1

    total_allele_count = int(sum(allele_counts))
    mean_alleles = float(np.mean(allele_counts)) if allele_counts else 0.0

    # Parsimony note: observing the maximum allele count at several loci raises
    # confidence in the MAC estimate; a single driving locus is weaker evidence.
    if max_alleles <= 2:
        confidence = "single-source consistent" if max_alleles > 0 else "no data"
    elif len(driving_loci) >= 3:
        confidence = "well supported"
    elif len(driving_loci) == 2:
        confidence = "moderately supported"
    else:
        confidence = "driven by a single locus (interpret with caution)"

    return {
        "method": "Maximum Allele Count (MAC)",
        "estimated_min_contributors": mac_noc,
        "max_alleles_at_a_locus": int(max_alleles),
        "driving_loci": sorted(set(driving_loci)),
        "allele_count_distribution": distribution,
        "total_allele_count": total_allele_count,
        "mean_alleles_per_locus": mean_alleles,
        "loci_evaluated": int(len(allele_counts)),
        "confidence": confidence,
    }


# ---------------------------------------------------------------------------
# Mixture proportion (Mx)
# ---------------------------------------------------------------------------

def estimate_mixture_proportions(
    mix_df: pd.DataFrame,
    *,
    estimated_contributors: Optional[int] = None,
) -> Dict[str, Any]:
    """
    Estimate a descriptive minor:major mixture proportion from coverage.

    When ``estimated_contributors`` exceeds
    :data:`MAX_CONTRIBUTORS_FOR_TWO_PERSON_MODEL` this declines to report: the
    minor:major split is a two-person construct with no valid generalization.

    The unambiguous signal for a two-person mixture comes from 4-allele loci
    (both contributors heterozygous with no shared allele): the two smallest
    peaks are the minor contributor, so minor_fraction = (c3 + c4) / total.
    Two-allele loci are uninformative for proportion (a shared/heterozygous major
    cannot be separated) and would bias the estimate toward 0.5, so they are not
    used for the headline figure. When no 4-allele locus exists we fall back to a
    coarser split over the remaining multi-allelic (3+) loci and flag it.

    Per-locus minor fractions are aggregated with percentiles to express spread
    without a parametric model.
    """
    mix_df = _as_mixture_frame(mix_df)

    if (
        estimated_contributors is not None
        and estimated_contributors > MAX_CONTRIBUTORS_FOR_TWO_PERSON_MODEL
    ):
        return _two_person_model_unavailable(
            estimated_contributors, "Mixture-proportion estimation"
        )

    per_locus: List[Dict[str, Any]] = []
    clean_fractions: List[float] = []   # from 4-allele loci (gold standard)
    coarse_fractions: List[float] = []  # from 3+-allele loci (fallback)

    for locus, group in mix_df.groupby("Locus"):
        cov_map = _coverage_by_allele(group)
        covs = sorted((c for c in cov_map.values() if c > 0), reverse=True)
        total = float(sum(covs))
        n = len(covs)
        if total <= 0 or n < 2:
            continue

        if n == 4:
            # Both contributors heterozygous, no sharing: the two smallest peaks
            # are the minor contributor (clean 2-person resolution).
            minor_fraction = float((covs[2] + covs[3]) / total)
            informative = True
            clean_fractions.append(minor_fraction)
        elif n == 3:
            # One shared allele: smallest peak approximates the minor's
            # unshared allele (~ m*T/2), so minor_fraction ~ 2*c3/total.
            minor_fraction = float(min(0.5, 2.0 * covs[2] / total))
            informative = True
            coarse_fractions.append(minor_fraction)
        else:
            # Two alleles cannot separate a heterozygous major; >=5 alleles imply
            # >2 contributors where a single minor proportion is ill-defined.
            minor_fraction = float(covs[1] / total)
            informative = False

        minor_fraction = max(0.0, min(0.5, minor_fraction))
        per_locus.append(
            {
                "Locus": str(locus),
                "alleles": int(n),
                "total_coverage": total,
                "minor_fraction": minor_fraction,
                "informative": informative,
                "ratio_major_minor": (
                    float((1.0 - minor_fraction) / minor_fraction)
                    if minor_fraction > 0
                    else None
                ),
            }
        )

    if clean_fractions:
        used = clean_fractions
        basis = "four_allele_loci"
    elif coarse_fractions:
        used = coarse_fractions
        basis = "three_allele_loci_approx"
    else:
        used = []
        basis = "insufficient_resolution"

    spread = _percentiles(used)
    minor = spread.get("q50")
    summary: Dict[str, Any] = {
        "available": True,
        "method": "Coverage-based minor:major split (4-allele loci preferred)",
        "basis": basis,
        "informative_loci": int(len(used)),
        "minor_proportion": minor,
        "major_proportion": (1.0 - minor) if minor is not None else None,
        "spread": spread,
        "per_locus": per_locus,
    }
    if minor is not None and minor > 0:
        summary["ratio_display"] = f"{(1.0 - minor) / minor:.2f}:1"
    else:
        summary["ratio_display"] = None
    return summary


# ---------------------------------------------------------------------------
# Per-locus diagnostics (PHR, stutter, balance)
# ---------------------------------------------------------------------------

def per_locus_diagnostics(
    mix_df: pd.DataFrame,
    *,
    low_coverage_threshold: float = 50.0,
    phr_warning_threshold: float = 0.6,
    stutter_warning_ratio: float = 0.15,
) -> Dict[str, Any]:
    """
    Compute per-locus quality metrics used in forensic review:

    - peak-height ratio (PHR) = min/max of the top two allele coverages,
    - back-stutter ratio = coverage(n-1 repeat) / coverage(n repeat) (max per locus),
    - allele load and total coverage,
    and surface human-readable flags for low coverage, imbalance, and stutter.
    """
    mix_df = _as_mixture_frame(mix_df)
    rows: List[Dict[str, Any]] = []
    flags: List[str] = []

    for locus, group in mix_df.groupby("Locus"):
        cov_map = _coverage_by_allele(group)
        if not cov_map:
            continue
        covs = sorted(cov_map.values(), reverse=True)
        total = float(sum(covs))
        n_alleles = len(cov_map)

        phr = None
        if len(covs) >= 2 and covs[0] > 0:
            phr = float(covs[1] / covs[0])

        # Back-stutter: a candidate peak one repeat below a true allele whose
        # coverage is a (small) fraction of that parent. Only count the pair when
        # the lower-repeat peak is smaller than its parent, otherwise the lower
        # peak is itself a genuine allele, not stutter. Genuine stutter ratios
        # therefore lie in (0, 1).
        max_stutter = None
        for allele, cov in cov_map.items():
            rep = _allele_repeat_value(allele)
            if rep is None or cov <= 0:
                continue
            parent_label_candidates = [
                a for a in cov_map
                if (_allele_repeat_value(a) is not None
                    and abs(_allele_repeat_value(a) - (rep + 1.0)) < 1e-6)
            ]
            for parent in parent_label_candidates:
                parent_cov = cov_map.get(parent, 0.0)
                if parent_cov > 0 and cov < parent_cov:
                    ratio = float(cov / parent_cov)
                    if max_stutter is None or ratio > max_stutter:
                        max_stutter = ratio

        row_flags: List[str] = []
        if total < low_coverage_threshold:
            row_flags.append("low_coverage")
        if phr is not None and phr < phr_warning_threshold and n_alleles == 2:
            row_flags.append("imbalance")
        if max_stutter is not None and max_stutter > stutter_warning_ratio:
            row_flags.append("elevated_stutter")
        if n_alleles > 2:
            row_flags.append("multi_allelic")

        rows.append(
            {
                "Locus": str(locus),
                "alleles": int(n_alleles),
                "total_coverage": total,
                "max_coverage": float(covs[0]) if covs else 0.0,
                "min_coverage": float(covs[-1]) if covs else 0.0,
                "peak_height_ratio": phr,
                "max_back_stutter_ratio": max_stutter,
                "flags": row_flags,
            }
        )
        for flag in row_flags:
            flags.append(f"{locus}:{flag}")

    phr_values = [r["peak_height_ratio"] for r in rows if r["peak_height_ratio"] is not None]
    stutter_values = [
        r["max_back_stutter_ratio"] for r in rows if r["max_back_stutter_ratio"] is not None
    ]

    return {
        "rows": rows,
        "summary": {
            "loci": int(len(rows)),
            "mean_peak_height_ratio": float(np.mean(phr_values)) if phr_values else None,
            "min_peak_height_ratio": float(np.min(phr_values)) if phr_values else None,
            "mean_back_stutter_ratio": float(np.mean(stutter_values)) if stutter_values else None,
            "max_back_stutter_ratio": float(np.max(stutter_values)) if stutter_values else None,
            "low_coverage_loci": int(sum(1 for r in rows if "low_coverage" in r["flags"])),
            "imbalanced_loci": int(sum(1 for r in rows if "imbalance" in r["flags"])),
            "elevated_stutter_loci": int(sum(1 for r in rows if "elevated_stutter" in r["flags"])),
        },
        "flag_count": int(len(flags)),
    }


# ---------------------------------------------------------------------------
# Degradation assessment
# ---------------------------------------------------------------------------

def assess_degradation(
    mix_df: pd.DataFrame,
    *,
    bp_per_repeat: float = 10.0,
    bp_table: Optional[Dict[str, Dict[str, float]]] = None,
) -> Dict[str, Any]:
    """
    Detect template degradation by regressing log(coverage) on fragment size.

    Fragment size is taken from an optional bp_table, otherwise approximated as
    repeat-number * bp_per_repeat (matching the Rust default). A pronounced
    negative slope and negative correlation indicate degradation, where larger
    fragments lose signal.
    """
    mix_df = _as_mixture_frame(mix_df)
    sizes: List[float] = []
    log_cov: List[float] = []
    scatter: List[Dict[str, float]] = []

    for locus, group in mix_df.groupby("Locus"):
        locus_key = str(locus)
        for allele, cov in zip(group["Allele"].astype(str), group["Coverage"]):
            amount = _safe_float(cov)
            if amount is None or amount <= 0:
                continue
            size = None
            if bp_table and locus_key in bp_table:
                size = _safe_float(bp_table[locus_key].get(str(allele)))
            if size is None:
                rep = _allele_repeat_value(allele)
                if rep is not None:
                    size = rep * bp_per_repeat
            if size is None or size <= 0:
                continue
            sizes.append(size)
            log_cov.append(math.log(amount))
            scatter.append({"size": float(size), "coverage": float(amount), "locus": locus_key})

    if len(sizes) < 3:
        return {
            "available": False,
            "reason": "Insufficient numeric allele/coverage pairs for regression.",
            "points": int(len(sizes)),
        }

    x = np.asarray(sizes, dtype=float)
    y = np.asarray(log_cov, dtype=float)
    slope, intercept = np.polyfit(x, y, 1)
    if np.std(x) > 0 and np.std(y) > 0:
        correlation = float(np.corrcoef(x, y)[0, 1])
    else:
        correlation = 0.0

    # Per-100bp signal retention from the slope (exp(slope*100)).
    retention_per_100bp = float(math.exp(float(slope) * 100.0))

    if slope >= -1e-4:
        level = "none"
    elif retention_per_100bp >= 0.7:
        level = "mild"
    elif retention_per_100bp >= 0.4:
        level = "moderate"
    else:
        level = "severe"

    return {
        "available": True,
        "model": "log(coverage) ~ fragment_size (OLS)",
        "slope": float(slope),
        "intercept": float(intercept),
        "correlation": correlation,
        "retention_per_100bp": retention_per_100bp,
        "degradation_level": level,
        "points": int(len(sizes)),
        "size_basis": "bp_table" if bp_table else f"repeat*{bp_per_repeat:g}bp",
        "scatter": scatter,
    }


# ---------------------------------------------------------------------------
# Complexity / informativeness + combined probability of exclusion
# ---------------------------------------------------------------------------

def mixture_complexity(
    mix_df: pd.DataFrame,
    allele_freqs: Optional[Dict[str, Dict[str, float]]] = None,
) -> Dict[str, Any]:
    """
    Summarize mixture complexity and, when allele frequencies are supplied,
    the locus informativeness (expected heterozygosity) and the combined
    probability of exclusion (CPE / RMNE).
    """
    mix_df = _as_mixture_frame(mix_df)
    allele_counts: List[int] = []
    multi_allelic = 0
    expected_het: List[float] = []
    cpe_inclusion_product = 1.0
    cpe_loci = 0

    for locus, group in mix_df.groupby("Locus"):
        observed = sorted({str(a) for a in group["Allele"].astype(str)})
        n_alleles = len(observed)
        if n_alleles == 0:
            continue
        allele_counts.append(n_alleles)
        if n_alleles > 2:
            multi_allelic += 1

        if allele_freqs and str(locus) in allele_freqs:
            freqs = allele_freqs[str(locus)]
            # Expected heterozygosity = 1 - sum(p_i^2) over all known alleles.
            squared = sum(float(p) ** 2 for p in freqs.values() if _safe_float(p) is not None)
            expected_het.append(max(0.0, 1.0 - squared))

            # Probability of inclusion for RMNE: (sum of observed-allele freqs)^2.
            observed_freq_sum = sum(
                float(freqs.get(a, 0.0)) for a in observed
            )
            observed_freq_sum = min(1.0, max(0.0, observed_freq_sum))
            pi_locus = observed_freq_sum ** 2
            cpe_inclusion_product *= pi_locus
            cpe_loci += 1

    mean_alleles = float(np.mean(allele_counts)) if allele_counts else 0.0
    max_alleles = int(max(allele_counts)) if allele_counts else 0
    loci = int(len(allele_counts))
    multi_fraction = float(multi_allelic / loci) if loci else 0.0

    # Complexity index in [0, 1]: blends multi-allelic fraction with normalized
    # mean allele load (2 alleles -> single-source baseline).
    load_component = max(0.0, (mean_alleles - 2.0) / 4.0)  # 6 alleles -> 1.0
    complexity_index = float(min(1.0, 0.5 * multi_fraction + 0.5 * load_component))

    out: Dict[str, Any] = {
        "loci": loci,
        "mean_alleles_per_locus": mean_alleles,
        "max_alleles_per_locus": max_alleles,
        "multi_allelic_loci": int(multi_allelic),
        "multi_allelic_fraction": multi_fraction,
        "complexity_index": complexity_index,
        "complexity_label": _complexity_label(complexity_index),
    }

    if expected_het:
        out["mean_expected_heterozygosity"] = float(np.mean(expected_het))
        out["informative_loci"] = int(len(expected_het))
    if cpe_loci > 0:
        cpe = 1.0 - cpe_inclusion_product
        out["combined_probability_of_exclusion"] = float(cpe)
        out["combined_probability_of_inclusion"] = float(cpe_inclusion_product)
        out["cpe_loci_used"] = int(cpe_loci)
        out["cpe_method"] = "RMNE: CPE = 1 - prod((sum observed allele freqs)^2)"

    return out


def _complexity_label(index: float) -> str:
    if index <= 0.0:
        return "single-source / simple"
    if index < 0.25:
        return "low complexity"
    if index < 0.5:
        return "moderate complexity"
    if index < 0.75:
        return "high complexity"
    return "very high complexity"


# ---------------------------------------------------------------------------
# Deterministic deconvolution (coverage-based contributor attribution)
# ---------------------------------------------------------------------------

def deterministic_deconvolution(
    mix_df: pd.DataFrame,
    minor_fraction: Optional[float] = None,
    *,
    homozygote_tolerance: float = 0.15,
    estimated_contributors: Optional[int] = None,
) -> Dict[str, Any]:
    """
    Attribute observed alleles to a Major / Minor contributor from coverage alone.

    For a two-person mixture with minor proportion ``m`` each observed allele's
    within-locus share is compared to the four expected single-allele shares for
    a 2-person model -- major heterozygous (1-m)/2, major homozygous (1-m), minor
    heterozygous m/2, minor homozygous m -- and assigned to the nearest one.

    This is a transparent, model-light deconvolution that runs without the PG
    engine; it yields per-locus contributor allele sets, attributed coverage
    shares, an attribution confidence, and a consistency check against the global
    mixture proportion. PG-based genotypes (when available) remain the richer,
    preferred output and are layered on top of this in the server.

    When ``estimated_contributors`` exceeds
    :data:`MAX_CONTRIBUTORS_FOR_TWO_PERSON_MODEL` this declines to report rather
    than forcing every allele into a Major/Minor bucket that cannot describe the
    mixture.
    """
    if not isinstance(mix_df, pd.DataFrame) or mix_df.empty:
        return {"available": False, "reason": "No mixture data available."}

    if (
        estimated_contributors is not None
        and estimated_contributors > MAX_CONTRIBUTORS_FOR_TWO_PERSON_MODEL
    ):
        return _two_person_model_unavailable(
            estimated_contributors, "Deterministic deconvolution"
        )

    df = mix_df.copy()
    df["Locus"] = df["Locus"].astype(str)
    df["Allele"] = df["Allele"].astype(str)
    df["Coverage"] = pd.to_numeric(df["Coverage"], errors="coerce").fillna(0.0)

    if minor_fraction is None:
        minor_fraction = estimate_mixture_proportions(
            df, estimated_contributors=estimated_contributors
        ).get("minor_proportion")
    m = _safe_float(minor_fraction)
    if m is None or not (0.0 < m <= 0.5):
        m = 0.5  # fall back to balanced assumption when proportion is unknown

    expected = {
        "Major": {"het": (1.0 - m) / 2.0, "hom": (1.0 - m)},
        "Minor": {"het": m / 2.0, "hom": m},
    }

    per_locus: List[Dict[str, Any]] = []
    attributed_minor_shares: List[float] = []
    chart_rows: List[Dict[str, Any]] = []

    for locus, group in df.groupby("Locus"):
        cov_map = _coverage_by_allele(group)
        total = float(sum(cov_map.values()))
        if total <= 0:
            continue

        allele_rows: List[Dict[str, Any]] = []
        major_cov = 0.0
        minor_cov = 0.0
        for allele, cov in sorted(cov_map.items(), key=lambda kv: kv[1], reverse=True):
            share = cov / total if total > 0 else 0.0
            # Nearest expected share across contributor x zygosity.
            best_label = None
            best_dist = None
            for contributor, zyg_map in expected.items():
                for _zyg, exp_share in zyg_map.items():
                    dist = abs(share - exp_share)
                    if best_dist is None or dist < best_dist:
                        best_dist = dist
                        best_label = contributor
            confidence = max(0.0, 1.0 - (best_dist / max(m, 1e-6)))
            allele_rows.append(
                {
                    "allele": allele,
                    "coverage": cov,
                    "share": share,
                    "assigned": best_label,
                    "confidence": float(min(1.0, confidence)),
                }
            )
            if best_label == "Major":
                major_cov += cov
            else:
                minor_cov += cov

        # A single observed allele is shared/ambiguous -> attribute to both.
        if len(allele_rows) == 1:
            allele_rows[0]["assigned"] = "Shared"
            major_cov = total * (1.0 - m)
            minor_cov = total * m

        attributed_minor_share = minor_cov / total if total > 0 else None
        if attributed_minor_share is not None:
            attributed_minor_shares.append(attributed_minor_share)

        major_alleles = [r["allele"] for r in allele_rows if r["assigned"] in ("Major", "Shared")]
        minor_alleles = [r["allele"] for r in allele_rows if r["assigned"] in ("Minor", "Shared")]
        mean_conf = (
            float(np.mean([r["confidence"] for r in allele_rows])) if allele_rows else None
        )

        per_locus.append(
            {
                "Locus": str(locus),
                "total_coverage": total,
                "alleles": allele_rows,
                "major_alleles": major_alleles,
                "minor_alleles": minor_alleles,
                "attributed_major_share": (major_cov / total) if total > 0 else None,
                "attributed_minor_share": attributed_minor_share,
                "mean_confidence": mean_conf,
                "consistency_with_mixture": (
                    float(1.0 - min(1.0, abs((attributed_minor_share or 0.0) - m) / max(m, 1e-6)))
                    if attributed_minor_share is not None
                    else None
                ),
            }
        )
        chart_rows.append(
            {
                "Locus": str(locus),
                "major_coverage": float(major_cov),
                "minor_coverage": float(minor_cov),
            }
        )

    agreement = None
    if attributed_minor_shares:
        diffs = [abs(s - m) / max(m, 1e-6) for s in attributed_minor_shares]
        agreement = float(max(0.0, 1.0 - np.mean(diffs)))

    return {
        "available": True,
        "method": "Coverage-based nearest-expected-share attribution (2-person model)",
        "assumed_minor_proportion": m,
        "per_locus": per_locus,
        "chart": chart_rows,
        "summary": {
            "loci_resolved": int(len(per_locus)),
            "mean_attributed_minor_share": (
                float(np.mean(attributed_minor_shares)) if attributed_minor_shares else None
            ),
            "agreement_with_mixture_proportion": agreement,
        },
    }


# ---------------------------------------------------------------------------
# Orchestrator
# ---------------------------------------------------------------------------

def compute_advanced_interpretation(
    mix_df: pd.DataFrame,
    allele_freqs: Optional[Dict[str, Dict[str, float]]] = None,
    *,
    bp_table: Optional[Dict[str, Dict[str, float]]] = None,
    bp_per_repeat: float = 10.0,
) -> Dict[str, Any]:
    """
    Run the full advanced-interpretation suite over a QC-filtered mixture frame.

    Expects columns Locus, Allele, Coverage. Returns a single JSON-safe dict;
    individual sections degrade gracefully (returning empty/None) rather than
    raising when the data is too sparse.
    """
    if not isinstance(mix_df, pd.DataFrame) or mix_df.empty:
        return {"available": False, "reason": "No mixture data available."}

    required = {"Locus", "Allele", "Coverage"}
    if not required.issubset(mix_df.columns):
        missing = ", ".join(sorted(required.difference(mix_df.columns)))
        return {"available": False, "reason": f"Missing required columns: {missing}."}

    df = mix_df.copy()
    df["Locus"] = df["Locus"].astype(str)
    df["Allele"] = df["Allele"].astype(str)
    df["Coverage"] = pd.to_numeric(df["Coverage"], errors="coerce").fillna(0.0)

    noc = estimate_number_of_contributors(df)
    estimated_contributors = noc.get("estimated_min_contributors")
    proportions = estimate_mixture_proportions(
        df, estimated_contributors=estimated_contributors
    )
    diagnostics = per_locus_diagnostics(df)
    degradation = assess_degradation(df, bp_per_repeat=bp_per_repeat, bp_table=bp_table)
    complexity = mixture_complexity(df, allele_freqs)

    headline = _build_headline(noc, proportions, complexity, degradation)

    return {
        "available": True,
        "headline": headline,
        "number_of_contributors": noc,
        "mixture_proportions": proportions,
        "locus_diagnostics": diagnostics,
        "degradation": degradation,
        "complexity": complexity,
    }


def _build_headline(noc, proportions, complexity, degradation) -> List[str]:
    points: List[str] = []
    noc_value = noc.get("estimated_min_contributors")
    if noc_value:
        points.append(
            f"Estimated minimum of {noc_value} contributor(s) by Maximum Allele Count "
            f"({noc.get('confidence', 'see detail')})."
        )
    ratio = proportions.get("ratio_display")
    minor = proportions.get("minor_proportion")
    if ratio and minor is not None:
        points.append(
            f"Approximate mixture ratio {ratio} (minor component ~{minor * 100:.1f}% of template)."
        )
    elif isinstance(proportions, dict) and proportions.get("available") is False:
        # State the omission rather than leaving a silent gap in the report.
        points.append(
            "Minor:major mixture proportion was not estimated: "
            + str(proportions.get("reason", "not available."))
        )
    label = complexity.get("complexity_label")
    if label:
        points.append(f"Mixture complexity assessed as {label}.")
    cpe = complexity.get("combined_probability_of_exclusion")
    if cpe is not None:
        points.append(f"Combined probability of exclusion (RMNE) = {cpe:.6g}.")
    if isinstance(degradation, dict) and degradation.get("available"):
        level = degradation.get("degradation_level")
        if level and level != "none":
            points.append(
                f"Template degradation appears {level} "
                f"(signal retention ~{degradation.get('retention_per_100bp', 0) * 100:.0f}% per 100 bp)."
            )
        else:
            points.append("No appreciable template degradation detected.")
    return points
