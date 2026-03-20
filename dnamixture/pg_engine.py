"""
Rust-backed probabilistic genotyping adapter for InferMix.

Author: Moses Kalule

This module validates PG configuration, prepares locus observations, and forwards
enhanced Bayesian mixture interpretation requests into the compiled Rust backend.
"""
from __future__ import annotations

import json
from dataclasses import dataclass
from typing import Dict, Optional, Tuple

import numpy as np
import pandas as pd

from .frequency_utils import validate_frequency_coverage
from .qc_policy import apply_pg_qc_filter, standardize_qc_columns
from .rust_backend import require_rust_backend, rust_backend_info

__author__ = "Moses Kalule"


AlleleFreqs = Dict[str, Dict[str, float]]
Genotype = Tuple[str, str]


def _validate_pg_config(cfg: "PGConfig") -> None:
    if int(cfg.K) < 1:
        raise ValueError("K must be >= 1")
    if int(cfg.iters) < 1:
        raise ValueError("iters must be >= 1")
    if int(cfg.burn) < 0:
        raise ValueError("burn must be >= 0")
    if int(cfg.thin) < 1:
        raise ValueError("thin must be >= 1")
    if float(cfg.kappa) <= 0:
        raise ValueError("kappa must be > 0")


def _normalize_allele_freqs(allele_freqs: Optional[AlleleFreqs]) -> AlleleFreqs:
    return {
        str(locus): {
            str(allele): float(value)
            for allele, value in (freq_map or {}).items()
        }
        for locus, freq_map in (allele_freqs or {}).items()
    }


def _normalize_bp_table(bp_table: Optional[Dict[str, Dict[str, float]]]) -> Optional[Dict[str, Dict[str, float]]]:
    if not bp_table:
        return None
    return {
        str(locus): {
            str(allele): float(value)
            for allele, value in (row or {}).items()
        }
        for locus, row in bp_table.items()
    }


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
            _normalize_bp_table(bp_table),
        )
    )


@dataclass
class PGConfig:
    K: int = 2
    iters: int = 3500
    burn: int = 1200
    thin: int = 5

    theta: float = 0.01
    kappa: float = 15.0
    seed: int = 1337
    alpha_w: float = 1.0

    a_scale: float = 2.0
    b_scale: float = 0.1

    a_drop: float = 2.0
    b_drop: float = 8.0

    a_beta_cov: float = 2.0
    b_beta_cov: float = 1.0
    a_beta_len: float = 2.0
    b_beta_len: float = 0.5

    a_dropin: float = 1.0
    b_dropin: float = 99.0

    a_rho: float = 1.5
    b_rho: float = 8.5

    a_delta: float = 2.0
    b_delta: float = 100.0

    frag_mode: str = "repeat10"
    bp_table: Optional[Dict[str, Dict[str, float]]] = None

    a_kappa: float = 2.0
    b_kappa: float = 7.5


class ProbabilisticGenotyper:
    def __init__(self, mix_df, allele_freqs: Optional[AlleleFreqs], cfg: PGConfig):
        _validate_pg_config(cfg)
        self.df = apply_pg_qc_filter(standardize_qc_columns(mix_df.copy()))
        self.freqs = validate_frequency_coverage(
            allele_freqs,
            [("mixture", self.df)],
            context="probabilistic genotyping",
        )
        self.cfg = cfg
        self._rust_backend = require_rust_backend("prepare_pg_observations", "run_pg_fit_json")
        self.backend_info = rust_backend_info()
        self.obs = self._prepare_observations()
        if not self.obs:
            raise ValueError("No usable loci remain after QC filtering")

    def _prepare_observations(self):
        required = {"Locus", "Allele", "Coverage"}
        missing = required.difference(self.df.columns)
        if missing:
            raise ValueError(
                "Mixture dataframe missing required columns: " + ", ".join(sorted(missing))
            )

        records = [
            (str(row.Locus), str(row.Allele), float(row.Coverage))
            for row in self.df.loc[:, ["Locus", "Allele", "Coverage"]]
            .assign(
                Locus=lambda frame: frame["Locus"].astype(str),
                Allele=lambda frame: frame["Allele"].astype(str),
                Coverage=lambda frame: pd.to_numeric(frame["Coverage"], errors="coerce")
                .fillna(0.0)
                .astype(float),
            )
            .itertuples(index=False)
        ]
        prepared = self._rust_backend.prepare_pg_observations(records, self.freqs)
        out = {}
        for locus, payload in prepared.items():
            alleles, y, fvec, s_matrix = payload
            out[str(locus)] = (
                [str(allele) for allele in alleles],
                np.asarray(y, dtype=float),
                np.asarray(fvec, dtype=float),
                np.asarray(s_matrix, dtype=float),
            )
        return out

    def fit(self, suspect_long: Optional[Dict[str, Genotype]] = None) -> dict:
        _validate_pg_config(self.cfg)
        if suspect_long:
            validate_frequency_coverage(
                self.freqs,
                [("reference", suspect_long)],
                context="probabilistic genotyping",
            )
        payload = {
            "locus_obs": {
                str(locus): {
                    "alleles": [str(allele) for allele in alleles],
                    "y": np.asarray(y, dtype=float).tolist(),
                    "fvec": np.asarray(fvec, dtype=float).tolist(),
                    "s": np.asarray(s_matrix, dtype=float).tolist(),
                }
                for locus, (alleles, y, fvec, s_matrix) in self.obs.items()
            },
            "allele_freqs": self.freqs,
            "cfg": {
                "K": int(self.cfg.K),
                "iters": int(self.cfg.iters),
                "burn": int(self.cfg.burn),
                "thin": int(self.cfg.thin),
                "theta": float(self.cfg.theta),
                "seed": int(self.cfg.seed),
                "alpha_w": float(self.cfg.alpha_w),
                "a_drop": float(self.cfg.a_drop),
                "b_drop": float(self.cfg.b_drop),
                "a_beta_cov": float(self.cfg.a_beta_cov),
                "b_beta_cov": float(self.cfg.b_beta_cov),
                "a_beta_len": float(self.cfg.a_beta_len),
                "b_beta_len": float(self.cfg.b_beta_len),
                "a_dropin": float(self.cfg.a_dropin),
                "b_dropin": float(self.cfg.b_dropin),
                "a_rho": float(self.cfg.a_rho),
                "b_rho": float(self.cfg.b_rho),
                "a_delta": float(self.cfg.a_delta),
                "b_delta": float(self.cfg.b_delta),
                "frag_mode": str(self.cfg.frag_mode),
                "bp_table": _normalize_bp_table(self.cfg.bp_table),
                "a_kappa": float(self.cfg.a_kappa),
                "b_kappa": float(self.cfg.b_kappa),
            },
            "suspect_long": (
                {
                    str(locus): [str(genotype[0]), str(genotype[1])]
                    for locus, genotype in (suspect_long or {}).items()
                }
                if suspect_long
                else None
            ),
        }
        out = json.loads(self._rust_backend.run_pg_fit_json(json.dumps(payload)))
        out["compute_backend"] = self.backend_info
        return out


def run_pg_enhanced(
    mixture_df,
    allele_freqs,
    theta=0.01,
    K=2,
    iters=3000,
    burn=1000,
    thin=5,
    frag_mode="repeat10",
    bp_table=None,
    seed=1337,
    suspect_profile=None,
):
    cfg = PGConfig(
        K=K,
        iters=iters,
        burn=burn,
        thin=thin,
        theta=theta,
        seed=seed,
        frag_mode=frag_mode,
        bp_table=bp_table,
    )

    suspect_long = None
    if isinstance(suspect_profile, pd.DataFrame):
        if "Locus" not in suspect_profile.columns:
            raise ValueError("Suspect profile must include 'Locus'")
        if "Allele" not in suspect_profile.columns:
            allele_cols = [c for c in suspect_profile.columns if str(c).startswith("Allele")]
            if not allele_cols:
                raise ValueError("Suspect profile must include 'Allele' or 'Allele*' columns")
            suspect_profile = suspect_profile.melt(
                id_vars=["Locus"],
                value_vars=allele_cols,
                value_name="Allele",
            ).dropna(subset=["Allele"])

        suspect_long = {}
        for locus, group in suspect_profile.groupby("Locus"):
            alleles = sorted([str(a) for a in group["Allele"].tolist()])
            if len(alleles) == 1:
                alleles = alleles * 2
            elif len(alleles) > 2:
                alleles = alleles[:2]
            suspect_long[locus] = tuple(alleles)

    pg_df = mixture_df.copy()
    if suspect_long:
        existing = {
            locus: set(group["Allele"].astype(str))
            for locus, group in pg_df.groupby("Locus")
        }
        added_rows = []
        for locus, genotype in suspect_long.items():
            for allele in sorted(set(genotype)):
                if locus in existing and allele not in existing[locus]:
                    row = {col: None for col in pg_df.columns}
                    row["Locus"] = locus
                    row["Allele"] = allele
                    if "Coverage" in row:
                        row["Coverage"] = 0.0
                    if "Proportion" in row:
                        row["Proportion"] = 0.0
                    if "Proportion_pct" in row:
                        row["Proportion_pct"] = 0.0
                    if "QC Flag" in row:
                        row["QC Flag"] = "Pass"
                    added_rows.append(row)

        if added_rows:
            pg_df = pd.concat([pg_df, pd.DataFrame(added_rows)], ignore_index=True, sort=False)

    pg = ProbabilisticGenotyper(pg_df, allele_freqs, cfg)
    return pg.fit(suspect_long=suspect_long)
