"""
Grid-based probabilistic genotyping adapter for InferMix.

Author: Moses Kalule

This module validates locus observations and dispatches parameter-grid evaluation
to the compiled Rust backend for locus-wise posterior exploration.
"""
from __future__ import annotations

import math
from typing import Any, Dict, List, Optional, Tuple

import numpy as np

from .rust_backend import require_rust_backend

__author__ = "Moses Kalule"


_GRID_AXES = ("rho", "d", "r_in", "delta")


def aggregate_best_value(grid_results: Dict[str, list], param: str) -> Optional[float]:
    """Posterior-weighted modal value of a parameter, aggregated across loci."""
    agg: Dict[float, float] = {}
    for rows in grid_results.values():
        for row in rows or []:
            try:
                value = round(float(row[param]), 6)
            except Exception:
                continue
            agg[value] = agg.get(value, 0.0) + float(row.get("posterior", 0.0) or 0.0)
    if not agg:
        return None
    return max(agg, key=agg.get)


def refine_axis(values: List[float], best: Optional[float], points: int = 5) -> List[float]:
    """Build a finer axis bracketing the best value between its grid neighbours."""
    vals = sorted({float(v) for v in values})
    if best is None or len(vals) < 2:
        return vals
    if best in vals:
        i = vals.index(best)
    else:
        i = min(range(len(vals)), key=lambda j: abs(vals[j] - best))
    lo = vals[max(0, i - 1)]
    hi = vals[min(len(vals) - 1, i + 1)]
    if hi <= lo:
        return vals
    fine = [round(float(x), 6) for x in np.linspace(lo, hi, points)]
    return sorted(set(fine))


def merge_grid_stages(stage1: Dict[str, list], stage2: Dict[str, list]) -> Dict[str, list]:
    """
    Union the coarse and refined grid evaluations per locus and renormalize the
    posterior over the combined support using the log-likelihoods (comparable
    across stages under a uniform prior). Keeps global coverage while adding
    local resolution near the mode.
    """
    out: Dict[str, list] = {}
    for locus in set(stage1) | set(stage2):
        rows: Dict[tuple, Dict[str, float]] = {}
        for source in (stage1.get(locus, []), stage2.get(locus, [])):
            for row in source or []:
                try:
                    key = tuple(round(float(row[axis]), 6) for axis in _GRID_AXES)
                    loglik = float(row["loglik"])
                except Exception:
                    continue
                rows[key] = {
                    "rho": key[0],
                    "d": key[1],
                    "r_in": key[2],
                    "delta": key[3],
                    "loglik": loglik,
                }
        row_list = list(rows.values())
        if not row_list:
            continue
        max_ll = max(r["loglik"] for r in row_list)
        weights = [math.exp(r["loglik"] - max_ll) for r in row_list]
        total = sum(weights) or 1.0
        for row, weight in zip(row_list, weights):
            row["posterior"] = weight / total
        out[locus] = row_list
    return out


def summarize_grid(grid_results: Dict[str, list]) -> Dict[str, Any]:
    """
    Marginal posterior summaries per locus per parameter: MAP, posterior mean,
    standard deviation, and a weighted 90% credible interval. This gives the grid
    output quantitative precision (point estimate + spread) and specificity
    (per-parameter intervals) rather than a flat list of grid points.
    """
    summary: Dict[str, Any] = {}
    for locus, rows in grid_results.items():
        if not rows:
            continue
        best = max(rows, key=lambda r: float(r.get("posterior", 0.0) or 0.0))
        params: Dict[str, Any] = {}
        for axis in _GRID_AXES:
            vals = np.array([float(r[axis]) for r in rows], dtype=float)
            w = np.array([float(r.get("posterior", 0.0) or 0.0) for r in rows], dtype=float)
            wsum = float(w.sum()) or 1.0
            mean = float((vals * w).sum() / wsum)
            var = float((w * (vals - mean) ** 2).sum() / wsum)
            order = np.argsort(vals)
            sorted_vals = vals[order]
            cum = np.cumsum(w[order] / wsum)

            def _wq(q: float) -> float:
                idx = int(np.searchsorted(cum, q))
                idx = min(max(idx, 0), len(sorted_vals) - 1)
                return float(sorted_vals[idx])

            params[axis] = {
                "map": float(best[axis]),
                "mean": mean,
                "sd": math.sqrt(max(var, 0.0)),
                "q05": _wq(0.05),
                "q50": _wq(0.50),
                "q95": _wq(0.95),
            }
        summary[str(locus)] = {
            "map_posterior": float(best.get("posterior", 0.0) or 0.0),
            "map_loglik": float(best.get("loglik", 0.0) or 0.0),
            "grid_points": int(len(rows)),
            "parameters": params,
        }
    return summary


def _validate_observation_shapes(
    alleles: List[str],
    y: np.ndarray,
    f: np.ndarray,
    S: np.ndarray,
    locus: str,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    y = np.asarray(y, dtype=float)
    f = np.asarray(f, dtype=float)
    S = np.asarray(S, dtype=float)

    n = len(alleles)
    if n == 0:
        raise ValueError(f"Locus {locus} has no alleles")
    if y.shape != (n,):
        raise ValueError(
            f"Locus {locus} has mismatched coverage vector shape {y.shape}; expected {(n,)}"
        )
    if f.shape != (n,):
        raise ValueError(
            f"Locus {locus} has mismatched frequency vector shape {f.shape}; expected {(n,)}"
        )
    if S.shape != (n, n):
        raise ValueError(
            f"Locus {locus} has mismatched stutter matrix shape {S.shape}; expected {(n, n)}"
        )
    if np.any(y < 0):
        raise ValueError(f"Locus {locus} has negative coverage values")
    if np.any(f < 0):
        raise ValueError(f"Locus {locus} has negative allele frequencies")

    return y, f, S


def run_grid_pg(
    locus_obs: Dict[str, Tuple[List[str], np.ndarray, np.ndarray, np.ndarray]],
    frag_mode: str,
    bp_table: Optional[Dict[str, Dict[str, float]]],
    grid_rho: List[float],
    grid_d: List[float],
    grid_rin: List[float],
    grid_delta: List[float],
    kappa: float = 15.0,
):
    if not locus_obs:
        raise ValueError("No locus observations provided")

    grids = {
        "grid_rho": grid_rho,
        "grid_d": grid_d,
        "grid_rin": grid_rin,
        "grid_delta": grid_delta,
    }
    for name, values in grids.items():
        if values is None or len(values) == 0:
            raise ValueError(f"{name} must contain at least one value")

    payload = {}
    for locus, (alleles, y, fvec, S) in locus_obs.items():
        y, fvec, S = _validate_observation_shapes(alleles, y, fvec, S, str(locus))
        payload[str(locus)] = (
            [str(allele) for allele in alleles],
            y.tolist(),
            fvec.tolist(),
            S.tolist(),
        )

    backend = require_rust_backend("run_grid_pg")
    rust_out = backend.run_grid_pg(
        payload,
        str(frag_mode),
        [float(value) for value in grid_rho],
        [float(value) for value in grid_d],
        [float(value) for value in grid_rin],
        [float(value) for value in grid_delta],
        float(kappa),
        bp_table,
    )
    return {
        str(locus): [
            {
                str(key): float(value)
                for key, value in row.items()
            }
            for row in rows
        ]
        for locus, rows in rust_out.items()
    }
