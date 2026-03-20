"""
Grid-based probabilistic genotyping adapter for InferMix.

Author: Moses Kalule

This module validates locus observations and dispatches parameter-grid evaluation
to the compiled Rust backend for locus-wise posterior exploration.
"""
from __future__ import annotations

from typing import Dict, List, Optional, Tuple

import numpy as np

from .rust_backend import require_rust_backend

__author__ = "Moses Kalule"


def compute_bp_length(
    allele: str,
    locus: str,
    frag_mode: str,
    bp_table: Optional[Dict[str, Dict[str, float]]] = None,
) -> float:
    backend = require_rust_backend("compute_bp_length")
    return float(
        backend.compute_bp_length(
            str(allele),
            str(locus),
            str(frag_mode),
            bp_table,
        )
    )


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
