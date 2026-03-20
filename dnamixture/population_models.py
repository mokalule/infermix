"""
Deterministic population-statistical models for InferMix.

Author: Moses Kalule

This module validates mixture/frequency inputs and runs mixture-scale population
statistics through the compiled Rust backend.
"""
from __future__ import annotations

from typing import Dict

import pandas as pd

from .frequency_utils import validate_frequency_coverage
from .rust_backend import require_rust_backend

__author__ = "Moses Kalule"


def random_match_probability(
    mixture_df: pd.DataFrame,
    allele_freqs: Dict,
    theta: float = 0.01,
):
    """
    Compute deterministic mixture-scale population statistics using the compiled Rust backend.
    """
    if not {"Locus", "Allele", "Coverage"} <= set(mixture_df.columns):
        raise ValueError("mixture_df must include Locus, Allele, Coverage")

    df = mixture_df.copy()
    df["Locus"] = df["Locus"].astype(str)
    df["Allele"] = df["Allele"].astype(str)
    df["Coverage"] = pd.to_numeric(df["Coverage"], errors="coerce").fillna(0.0).astype(float)

    normalized_freqs = validate_frequency_coverage(
        allele_freqs,
        [("mixture", df)],
        context="population statistics",
    )
    records = [
        (str(row.Locus), str(row.Allele), float(row.Coverage))
        for row in df[["Locus", "Allele", "Coverage"]].itertuples(index=False)
    ]

    backend = require_rust_backend("random_match_probability")
    rmp, cpi, lr_proxy = backend.random_match_probability(
        records,
        normalized_freqs,
        float(theta),
    )
    return float(rmp), float(cpi), float(lr_proxy)
