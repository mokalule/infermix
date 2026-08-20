#!/usr/bin/env python3
"""
Freeze the Python/Rust implementation as golden fixtures for the R port.

The existing test suite has no numeric assertions and runs the sampler for 8-12
iterations, so it cannot detect a numerically wrong port. These fixtures are the
oracle: every value the R implementation produces is compared against them.

Python's json writer emits floats via repr(), which is the shortest string that
round-trips exactly, so the JSON is bit-exact for float64. A `_hex` sidecar of
float.hex() values is also written for the scalar results so that a one-ulp
difference is legible instead of invisible.

Run from the repo root:  python3 tools/capture_goldens.py
"""
from __future__ import annotations

import io
import json
import math
import os
import sys
from pathlib import Path
from typing import Any

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO))

import pandas as pd  # noqa: E402

import dnamixture_rust as rust  # noqa: E402

OUT = REPO / "inst" / "extdata" / "golden"
FIXTURES = OUT / "fixtures"


# --------------------------------------------------------------------------
# Shared input fixtures (also written to disk so R is fed byte-identical input)
# --------------------------------------------------------------------------

MIX_ROWS = [
    ("D3S1358", "15", 70, 1400), ("D3S1358", "16", 30, 600),
    ("vWA",     "17", 68, 1360), ("vWA",     "18", 32, 640),
    ("FGA",     "22", 71, 1420), ("FGA",     "24", 29, 580),
    ("D8S1179", "13", 66, 1320), ("D8S1179", "14", 34, 680),
    ("D21S11",  "28", 72, 1440), ("D21S11",  "30", 28, 560),
    ("D18S51",  "14", 69, 1380), ("D18S51",  "17", 31, 620),
    ("TH01",     "7", 67, 1340), ("TH01",     "9", 33, 660),
    ("D5S818",  "11", 70, 1400), ("D5S818",  "12", 30, 600),
]

# A single-allele locus is routine forensic data (homozygote, or dropout down to
# one peak) and is the highest-risk case for the JSON boundary, so it is frozen too.
SINGLE_ALLELE_ROWS = [("D3S1358", "15", 100, 1500), ("vWA", "17", 100, 1400)]

# Six alleles at a locus -> Maximum Allele Count gives 3 contributors, which is
# what actually trips the two-person-model guard (pg_enh_K only sets the requested
# PG contributor count; the guard reads the MAC estimate off the data).
THREE_PERSON_ROWS = [
    ("D3S1358", "14", 25, 900), ("D3S1358", "15", 24, 850), ("D3S1358", "16", 17, 600),
    ("D3S1358", "17", 15, 550), ("D3S1358", "18", 10, 300), ("D3S1358", "19",  9, 280),
    ("vWA",     "16", 25, 880), ("vWA",     "17", 24, 860), ("vWA",     "18", 17, 610),
    ("vWA",     "19", 15, 540), ("vWA",     "20", 10, 310), ("vWA",     "21",  9, 300),
    ("FGA",     "20", 25, 890), ("FGA",     "21", 24, 870), ("FGA",     "22", 17, 620),
    ("FGA",     "23", 15, 530), ("FGA",     "24", 10, 320), ("FGA",     "25",  9, 290),
]

MIXTURE_CSV = "#Type,Locus,Allele,QC Flag,Proportion,Coverage\n" + "".join(
    f"Mixture,{l},{a},Pass,{p},{c}\n" for l, a, p, c in MIX_ROWS
)
REFERENCE_CSV = "#Type,Locus,Allele_1,Allele_2,QC Flag\n" + "".join(
    f"Reference,{l},{a},{a},Pass\n" for l, a, p, _ in MIX_ROWS if p > 50
)
NONCONTRIB_CSV = "#Type,Locus,Allele_1,Allele_2,QC Flag\n" + "".join(
    f"Reference,{l},99,99,Pass\n" for l in dict.fromkeys(r[0] for r in MIX_ROWS)
)

FREQS: dict[str, dict[str, float]] = {}
for _l, _a, _p, _c in MIX_ROWS:
    FREQS.setdefault(_l, {})[_a] = 0.15 if _p > 50 else 0.20
for _l in list(FREQS):
    FREQS[_l]["99"] = 0.65


def _mixture_df(rows) -> pd.DataFrame:
    return pd.DataFrame(
        [
            {"#Type": "Mixture", "Locus": l, "Allele": a, "QC Flag": "Pass",
             "Proportion": float(p), "Coverage": float(c)}
            for l, a, p, c in rows
        ]
    )


def _hexify(obj: Any) -> Any:
    """Recursively replace floats with their exact hex representation."""
    if isinstance(obj, float):
        return obj.hex() if math.isfinite(obj) else str(obj)
    if isinstance(obj, dict):
        return {k: _hexify(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_hexify(v) for v in obj]
    return obj


def write(name: str, payload: Any, *, hex_sidecar: bool = False) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    path = OUT / f"{name}.json"
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=1, sort_keys=True)
        fh.write("\n")
    size = path.stat().st_size
    print(f"  wrote {path.relative_to(REPO)}  ({size/1024:.1f} KB)")
    if hex_sidecar:
        hpath = OUT / f"{name}.hex.json"
        with open(hpath, "w", encoding="utf-8") as fh:
            json.dump(_hexify(payload), fh, indent=1, sort_keys=True)
            fh.write("\n")
        print(f"  wrote {hpath.relative_to(REPO)}  (exact-bit sidecar)")


# --------------------------------------------------------------------------
# 1. The 11 Rust exports
# --------------------------------------------------------------------------

def capture_rust_units() -> dict:
    """
    Freeze every Rust export. The 7 no-RNG probes are the microscope used to
    bisect a post-port divergence: run_pg_fit_json is one opaque call over
    thousands of iterations, so without these a mismatch cannot be localized.
    """
    alleles = ["10", "11", "12", "13.3"]
    freqs_one = {"D3S1358": {"15": 0.25, "16": 0.20, "99": 0.55}}
    records = [(l, a, float(c)) for l, a, _p, c in MIX_ROWS]

    out: dict[str, Any] = {}

    # --- deterministic, no RNG: these pin the math ---
    out["compute_bp_length"] = {
        mode: rust.compute_bp_length("13.3", "D3S1358", mode, None)
        for mode in ("repeat", "repeat4", "repeat10", "unknown_mode")
    }
    out["compute_bp_length_bp_table"] = rust.compute_bp_length(
        "13.3", "D3S1358", "repeat10", {"D3S1358": {"13.3": 213.5}}
    )
    out["gamma_loglik"] = rust.gamma_loglik(
        [1400.0, 600.0, 12.0], [1350.0, 640.0, 20.0], 8.0
    )
    out["genotype_indicator"] = rust.genotype_indicator(alleles, ("11", "12"))
    out["genotype_indicator_homozygote"] = rust.genotype_indicator(alleles, ("11", "11"))
    out["genotype_copy_number"] = rust.genotype_copy_number(alleles, ("11", "12"))
    out["genotype_copy_number_homozygote"] = rust.genotype_copy_number(alleles, ("11", "11"))
    # stutter_matrix is deliberately NOT symmetric -- it is the transpose detector.
    out["stutter_matrix"] = rust.stutter_matrix(alleles)
    out["prior_any_contributor_match"] = {
        f"k{k}": rust.prior_any_contributor_match(freqs_one, "D3S1358", ("15", "16"), 0.01, k)
        for k in (1, 2, 3)
    }

    n = len(alleles)
    out["pg_locus_state"] = rust.pg_locus_state(
        alleles,
        [0.25, 0.20, 0.10, 0.45],                       # fvec
        rust.stutter_matrix(alleles),                    # stutter matrix
        [0.0, 0.5, 1.0, 1.5],                            # length_z
        [1.0, 1.0, 1.0, 1.0],                            # length_scale
        [0.6, 0.4],                                      # weights (K=2)
        [("11", "12"), ("10", "13.3")],                   # genotypes
        1200.0, 0.05, 0.01, 0.08, 0.02, 1.0, 0.5,
    )

    # --- crosses the boundary with real data ---
    out["prepare_pg_observations"] = rust.prepare_pg_observations(records, FREQS)
    rmp, cpi, lr_proxy = rust.random_match_probability(records, FREQS, 0.01)
    out["random_match_probability"] = {"rmp": rmp, "cpi": cpi, "lr_proxy": lr_proxy}

    # The Inf path: rmp == 0 yields lr_proxy = f64::INFINITY (lib.rs:449). serde
    # emits null for Inf, so the R boundary MUST encode a sentinel or silently
    # lose a live value that flips the conclusion text.
    #
    # Reaching it needs a realistic panel size, not a degenerate single locus:
    # p_locus is clamped to >= 1e-30, so rmp_log.exp() only underflows to exactly
    # 0.0 once enough loci accumulate. Measured: 20 loci -> 1e-240 (finite),
    # 30 loci -> 0.0 -> Inf. Modern STR/SNP panels are that large.
    inf_records = [(f"L{i:02d}", "1", 100.0) for i in range(30)]
    inf_freqs = {f"L{i:02d}": {"1": 1e-40, "2": 0.5} for i in range(30)}
    z_rmp, z_cpi, z_lr = rust.random_match_probability(inf_records, inf_freqs, 0.0)
    out["random_match_probability_inf_path"] = {
        "n_loci": 30,
        "rmp": z_rmp,
        "cpi": z_cpi,
        "lr_proxy": z_lr if math.isfinite(z_lr) else str(z_lr),
        "lr_proxy_is_inf": not math.isfinite(z_lr),
    }

    return out


# --------------------------------------------------------------------------
# 2. run_pg_fit_json + run_grid_pg
# --------------------------------------------------------------------------

def _pg_payload(rows, *, K: int, iters: int, burn: int, seed: int, suspect=None) -> dict:
    from dnamixture.pg_engine import PGConfig, ProbabilisticGenotyper

    cfg = PGConfig(K=K, iters=iters, burn=burn, thin=5, seed=seed)
    pg = ProbabilisticGenotyper(_mixture_df(rows), FREQS, cfg)
    return pg, cfg


def capture_pg_fit(rows, *, K: int, iters: int, burn: int, seed: int) -> dict:
    """Freeze the MCMC at a fixed seed. This is the primary numerical target."""
    from dnamixture.pg_engine import PGConfig, ProbabilisticGenotyper

    cfg = PGConfig(K=K, iters=iters, burn=burn, thin=5, seed=seed)
    pg = ProbabilisticGenotyper(_mixture_df(rows), FREQS, cfg)
    out = pg.fit()
    # backend_info records the host machine; drop it so goldens stay portable.
    out.pop("compute_backend", None)
    return out


def capture_grid_pg(rows) -> dict:
    from dnamixture.mixture_analysis import DNAMixtureAnalyzer

    an = DNAMixtureAnalyzer(_mixture_df(rows))
    an.detect_mixture()
    an.estimate_contributor_ratio()
    an.run_grid_pg(allele_freqs=FREQS)
    return {
        "grid_pg": an.results.get("grid_pg"),
        "grid_pg_summary": an.results.get("grid_pg_summary"),
        "grid_pg_meta": an.results.get("grid_pg_meta"),
    }


# --------------------------------------------------------------------------
# 3. The enriched /api/analyze results -- the report's TRUE input contract
# --------------------------------------------------------------------------

def capture_analyze(*, reference_csv: str | None, K: str, iters: int,
                    burn: int, chains: int, run_grid: bool) -> dict:
    """
    Capture via the Flask route, not export_results(). generate_report() consumes
    export_results() PLUS three server-only keys built at server.py:1636-1700
    (_build_contributor_summaries / _build_reference_comparison /
    _build_case_conclusion). Once app/server.py is deleted this schema is
    unrecoverable, so it must be frozen while the route still exists.
    """
    from app.server import app

    app.config["TESTING"] = True
    client = app.test_client()
    data = {
        "mixture": (io.BytesIO(MIXTURE_CSV.encode()), "mixture.csv"),
        "freqs": (io.BytesIO(json.dumps(FREQS).encode()), "freqs.json"),
        "run_pg_enhanced": "true",
        "run_grid_pg": "true" if run_grid else "false",
        "pg_enh_K": str(K),
        "pg_enh_iters": str(iters),
        "pg_enh_burn": str(burn),
        "pg_enh_thin": "5",
        "pg_enh_seed": "1337",
        "pg_enh_chains": str(chains),
        "theta": "0.01",
    }
    if reference_csv is not None:
        data["suspect"] = (io.BytesIO(reference_csv.encode()), "reference.csv")

    resp = client.post("/api/analyze", data=data, content_type="multipart/form-data")
    if resp.status_code != 200:
        raise SystemExit(f"/api/analyze failed {resp.status_code}: {str(resp.get_json())[:400]}")
    return resp.get_json()


# --------------------------------------------------------------------------
# 4. The 7 figure data payloads -- the only spec for r_plot_renderer.R
# --------------------------------------------------------------------------

def capture_figure_payloads(results: dict) -> dict:
    """
    Intercept render_plot_png to record the `data` dict each figure builder passes
    to R. report_generator.py:798-1005 constructs these shapes and dies with the
    port, so they are the sole specification of what each renderer expects.
    """
    import dnamixture.report_generator as rg

    captured: list[dict] = []
    # 1x1 transparent PNG so the report still assembles while we intercept.
    stub_png = bytes.fromhex(
        "89504e470d0a1a0a0000000d494844520000000100000001080600000"
        "01f15c4890000000a49444154789c6300010000050001od".replace("od", "0d")
    )
    real = rg.render_plot_png

    def spy(kind, data, **kwargs):
        captured.append({"kind": kind, "data": data, "kwargs": kwargs})
        try:
            return real(kind, data, **kwargs)
        except Exception:
            return stub_png

    rg.render_plot_png = spy
    try:
        rg.generate_report(results)
    finally:
        rg.render_plot_png = real

    return {"order": [c["kind"] for c in captured], "payloads": captured}


# --------------------------------------------------------------------------

def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    FIXTURES.mkdir(parents=True, exist_ok=True)

    print("Input fixtures")
    (FIXTURES / "mixture.csv").write_text(MIXTURE_CSV, encoding="utf-8")
    (FIXTURES / "reference.csv").write_text(REFERENCE_CSV, encoding="utf-8")
    (FIXTURES / "noncontributor.csv").write_text(NONCONTRIB_CSV, encoding="utf-8")
    (FIXTURES / "freqs.json").write_text(json.dumps(FREQS, indent=1, sort_keys=True), encoding="utf-8")
    single = "#Type,Locus,Allele,QC Flag,Proportion,Coverage\n" + "".join(
        f"Mixture,{l},{a},Pass,{p},{c}\n" for l, a, p, c in SINGLE_ALLELE_ROWS)
    (FIXTURES / "single_allele_mixture.csv").write_text(single, encoding="utf-8")
    three = "#Type,Locus,Allele,QC Flag,Proportion,Coverage\n" + "".join(
        f"Mixture,{l},{a},Pass,{p},{c}\n" for l, a, p, c in THREE_PERSON_ROWS)
    (FIXTURES / "three_person_mixture.csv").write_text(three, encoding="utf-8")
    for f in sorted(FIXTURES.iterdir()):
        print(f"  wrote {f.relative_to(REPO)}")

    print("\n1. Rust exports (11 functions)")
    write("rust_units", capture_rust_units(), hex_sidecar=True)

    print("\n2. MCMC at seed=1337 (3 loci, K=2, iters=2000)")
    write("pg_fit_k2", capture_pg_fit(MIX_ROWS[:6], K=2, iters=2000, burn=500, seed=1337),
          hex_sidecar=True)

    print("\n3. MCMC on a single-allele locus (boundary regression case)")
    write("pg_fit_single_allele",
          capture_pg_fit(SINGLE_ALLELE_ROWS, K=2, iters=500, burn=100, seed=1337))

    print("\n4. Grid PG")
    write("grid_pg", capture_grid_pg(MIX_ROWS[:6]), hex_sidecar=True)

    # The raw Rust grid call as well as the orchestrated result: the R port
    # compares against this directly, without reimplementing the two-stage
    # refinement wrapper first.
    records = [(l, a, float(c)) for l, a, _p, c in MIX_ROWS[:6]]
    obs = rust.prepare_pg_observations(records, FREQS)
    write("grid_pg_raw", {
        "grid_rho": [0.0, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30],
        "grid_d": [0.0, 0.05, 0.10, 0.20, 0.30, 0.40],
        "grid_rin": [0.00, 0.02, 0.04, 0.06, 0.08, 0.10],
        "grid_delta": [0.000, 0.005, 0.010, 0.015, 0.020],
        "kappa": 15.0,
        "result": rust.run_grid_pg(
            obs, "repeat10",
            [0.0, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30],
            [0.0, 0.05, 0.10, 0.20, 0.30, 0.40],
            [0.00, 0.02, 0.04, 0.06, 0.08, 0.10],
            [0.000, 0.005, 0.010, 0.015, 0.020],
            15.0, None,
        ),
    }, hex_sidecar=True)

    print("\n5. Enriched /api/analyze -- the report's input contract (K=2, with reference)")
    enriched = capture_analyze(reference_csv=REFERENCE_CSV, K="2", iters=2000,
                               burn=500, chains=2, run_grid=True)
    write("analyze_k2_enriched", enriched)

    print("\n6. Known non-contributor (LR must stay far below the true contributor)")
    write("analyze_k2_noncontributor",
          capture_analyze(reference_csv=NONCONTRIB_CSV, K="2", iters=2000,
                          burn=500, chains=2, run_grid=False))

    print("\n7. K=3 -- freezes CURRENT two-person-model behaviour before it changes")
    write("analyze_k3", capture_analyze(reference_csv=REFERENCE_CSV, K="3", iters=1000,
                                        burn=300, chains=2, run_grid=False))

    print("\n8. Two-person-model guard on a genuine 3-contributor mixture")
    from dnamixture.advanced_interpretation import (
        compute_advanced_interpretation,
        deterministic_deconvolution,
    )
    three_df = _mixture_df(THREE_PERSON_ROWS)[["Locus", "Allele", "Coverage"]]
    advanced_three = compute_advanced_interpretation(three_df, FREQS)
    noc_three = advanced_three["number_of_contributors"]["estimated_min_contributors"]
    write("advanced_interpretation_k3_guard", {
        "estimated_min_contributors": noc_three,
        "advanced_interpretation": advanced_three,
        "deterministic_deconvolution": deterministic_deconvolution(
            three_df, estimated_contributors=noc_three
        ),
    })
    # Same estimators on a two-person mixture, for the contrast case.
    two_df = _mixture_df(MIX_ROWS)[["Locus", "Allele", "Coverage"]]
    advanced_two = compute_advanced_interpretation(two_df, FREQS)
    write("advanced_interpretation_k2", {
        "estimated_min_contributors": advanced_two["number_of_contributors"]["estimated_min_contributors"],
        "advanced_interpretation": advanced_two,
    })

    print("\n9. Figure data payloads (the r_plot_renderer.R input spec)")
    write("figure_payloads", capture_figure_payloads(enriched))

    print("\nDone. Goldens in", OUT.relative_to(REPO))


if __name__ == "__main__":
    main()
