"""
Core DNA mixture-analysis orchestration for InferMix.

Author: Moses Kalule

This module combines QC-aware mixture preparation, deterministic population statistics,
reference comparison support, and Rust-backed probabilistic genotyping workflows.
"""

from __future__ import annotations
import numpy as np
import pandas as pd
from typing import Optional, Dict, Any
from dataclasses import dataclass

# Original imports
from .population_models import random_match_probability
from .pg_engine import ProbabilisticGenotyper, PGConfig
from .qc_policy import (
    apply_pg_qc_filter,
    apply_summary_qc_filter,
    describe_qc_policy,
    standardize_qc_columns,
)
from .frequency_utils import validate_frequency_coverage
from .rust_backend import rust_backend_info

# NEW: Grid PG (with adaptive refinement + marginal posterior summaries)
from .pg_grid import (
    run_grid_pg,
    refine_axis,
    aggregate_best_value,
    merge_grid_stages,
    summarize_grid,
)

# NEW: advanced descriptive interpretation
from .advanced_interpretation import compute_advanced_interpretation

# NEW: multi-chain MCMC convergence diagnostics + pooling
from .pg_diagnostics import combine_mcmc_chains

__author__ = "Moses Kalule"


###############################
# Kinship / IBD / UAF helpers #
###############################

def ibd_coeffs(mode: str):
    m = (mode or "unrelated").lower()
    if m in ("unrelated","u","hd"):         return (1.0, 0.0, 0.0)
    if m in ("sibling","full_sib","fs"):    return (0.25, 0.5, 0.25)
    if m in ("parent_child","pc","parent-child"): return (0.0, 1.0, 0.0)
    return (1.0, 0.0, 0.0)

def kinship_genotype_prior(a, b, freqs: dict, theta: float, mode: str):
    p = float(freqs.get(a, 1e-9))
    q = float(freqs.get(b, 1e-9))

    if a == b:
        hw = p * (theta + (1 - theta) * p)
    else:
        hw = 2 * p * q * (1 - theta)

    if mode in ("unrelated","u","hd"):
        return max(hw, 1e-12)

    k0, k1, k2 = ibd_coeffs(mode)
    adj = k0*1.0 + k1*(p+q) + k2*(1.0 if a==b else 0.0)
    return max(hw * adj, 1e-12)

def uaf_adjust(freqs_by_locus: dict, db_size: int | None = None):
    if not freqs_by_locus: 
        return {}
    out = {}
    for locus, m in freqs_by_locus.items():
        alleles = list(m.keys())
        if not alleles:
            continue
        if db_size and db_size > 0:
            A = len(alleles)
            out[locus] = {a: (m[a]*db_size + 1.0)/(db_size + A) for a in alleles}
        else:
            s = sum(m.values()) + len(alleles)
            out[locus] = {a: (m[a] + 1.0)/s for a in alleles}
    return out


@dataclass
class Hypotheses:
    prosecution: str = "unrelated"
    defense: str = "unrelated"


#################################
# Main Analyzer Class (ORIGINAL)
#################################

class DNAMixtureAnalyzer:
    """
    Your original mixture analysis class.
    Enhanced PG and Grid PG are added without removing legacy PG.
    """
    def __init__(self, dataframe: pd.DataFrame, include_artifacts: bool = False):
        self.raw_df = standardize_qc_columns(dataframe.copy())
        self.df = self.raw_df.copy()

        # Ensure proportions
        if "Proportion_pct" not in self.df.columns:
            if "Proportion" in self.df.columns:
                self.df["Proportion_pct"] = (
                    self.df["Proportion"].astype(str)
                        .str.replace("%","",regex=False)
                        .astype(float)
                )
            else:
                raise ValueError("DataFrame must include 'Proportion_pct' or 'Proportion'")

        self.df["Coverage"] = pd.to_numeric(
            self.df.get("Coverage", 0), errors="coerce"
        ).fillna(0).astype(float)

        if "Allele" not in self.df.columns:
            raise ValueError("DataFrame must include 'Allele'")

        self.df["Allele"] = self.df["Allele"].astype(str)

        self.raw_df = self.df.copy()
        self.df = apply_summary_qc_filter(self.raw_df, include_artifacts=include_artifacts)

        self.results: Dict[str, Any] = {}
        self.results["qc_policy"] = describe_qc_policy(self.raw_df)


    def _pg_input_df(self) -> pd.DataFrame:
        return apply_pg_qc_filter(self.raw_df)


    def _augment_pg_df_with_profile_alleles(
        self,
        pg_df: pd.DataFrame,
        suspect_long: Optional[Dict[str, tuple]],
    ) -> pd.DataFrame:
        if not suspect_long or pg_df.empty:
            return pg_df

        existing = {
            locus: set(grp["Allele"].astype(str))
            for locus, grp in pg_df.groupby("Locus")
        }
        rows = []
        for locus, genotype in suspect_long.items():
            if locus not in existing:
                continue
            for allele in sorted(set(str(a) for a in genotype)):
                if allele in existing[locus]:
                    continue
                row = {col: None for col in pg_df.columns}
                row["Locus"] = locus
                row["Allele"] = allele
                if "Coverage" in row:
                    row["Coverage"] = 0.0
                if "Proportion_pct" in row:
                    row["Proportion_pct"] = 0.0
                if "Proportion" in row:
                    row["Proportion"] = 0.0
                if "QC Flag" in row:
                    row["QC Flag"] = "Pass"
                rows.append(row)

        if not rows:
            return pg_df

        return pd.concat([pg_df, pd.DataFrame(rows)], ignore_index=True, sort=False)


    def _validated_allele_freqs(
        self,
        allele_freqs: Optional[dict],
        analysis_df: Optional[pd.DataFrame] = None,
        context: str = "analysis",
    ) -> Dict[str, Dict[str, float]]:
        required_df = analysis_df if isinstance(analysis_df, pd.DataFrame) else self.df
        return validate_frequency_coverage(
            allele_freqs,
            [("mixture", required_df)],
            context=context,
        )


    def _profile_to_long_frame(self, profile: pd.DataFrame) -> pd.DataFrame:
        if "Locus" not in profile.columns:
            raise ValueError("Suspect profile must include 'Locus'")

        sp = profile.copy()
        column_labels = pd.Index([str(col) for col in sp.columns])
        plain_allele_mask = column_labels == "Allele"
        wide_allele_cols = [
            col for col, label in zip(sp.columns, column_labels)
            if label.startswith("Allele") and label != "Allele"
        ]

        if plain_allele_mask.sum() == 1 and not wide_allele_cols:
            sp = sp.loc[:, ["Locus", "Allele"]].dropna(subset=["Allele"])
        else:
            if plain_allele_mask.sum() > 1 and not wide_allele_cols:
                allele_frame = sp.loc[:, plain_allele_mask].copy()
                allele_frame.columns = [f"Allele_{idx + 1}" for idx in range(allele_frame.shape[1])]
                sp = pd.concat([sp.loc[:, ~plain_allele_mask], allele_frame], axis=1)
                wide_allele_cols = list(allele_frame.columns)
            elif not wide_allele_cols:
                wide_allele_cols = [
                    col for col, label in zip(sp.columns, column_labels)
                    if label.startswith("Allele")
                ]

            if not wide_allele_cols:
                raise ValueError("Suspect profile must include 'Allele' or 'Allele*' columns")

            sp = sp.melt(
                id_vars=["Locus"],
                value_vars=wide_allele_cols,
                value_name="Allele",
            ).dropna(subset=["Allele"])

        sp["Allele"] = sp["Allele"].astype(str)
        return sp[["Locus", "Allele"]].copy()


    def _pg_model_selection_metrics(
        self,
        pg_output: Dict[str, Any],
        k_val: int,
        nobs: int,
        nloci: int,
    ) -> Dict[str, Any]:
        trace = pg_output.get("trace") if isinstance(pg_output, dict) else {}
        loglik_trace = trace.get("loglik_mean") if isinstance(trace, dict) else None
        usable_loglik = []

        if isinstance(loglik_trace, list):
            for value in loglik_trace:
                try:
                    num = float(value)
                except Exception:
                    continue
                if np.isfinite(num):
                    usable_loglik.append(num)

        loglik_proxy = max(usable_loglik) if usable_loglik else None
        loglik_source = "max_retained_loglik" if usable_loglik else None

        if loglik_proxy is None:
            bayesian_stats = pg_output.get("bayesian_model_stats") if isinstance(pg_output, dict) else {}
            fallback_loglik = bayesian_stats.get("posterior_mean_loglik") if isinstance(bayesian_stats, dict) else None
            try:
                fallback_num = float(fallback_loglik)
            except Exception:
                fallback_num = None
            if fallback_num is not None and np.isfinite(fallback_num):
                loglik_proxy = fallback_num
                loglik_source = "posterior_mean_loglik"

        locus_count = max(1, int(nloci))
        contributor_terms = max(int(k_val) - 1, 0)
        contributor_locus_terms = 2 * max(1, int(k_val)) * locus_count
        locus_parameter_terms = 5 * locus_count
        global_terms = 3
        num_params = contributor_terms + contributor_locus_terms + locus_parameter_terms + global_terms
        bic_proxy = (
            float(-2.0 * loglik_proxy + num_params * np.log(max(1, int(nobs))))
            if loglik_proxy is not None
            else None
        )

        return {
            "K": int(k_val),
            "bic_proxy": bic_proxy,
            "logL_proxy": float(loglik_proxy) if loglik_proxy is not None else None,
            "loglik_source": loglik_source,
            "num_params_approx": int(num_params),
        }


    def _infer_auto_k_choices(
        self,
        pg_df: pd.DataFrame,
        max_auto_k: int = 5,
    ) -> Dict[str, Any]:
        if not isinstance(pg_df, pd.DataFrame) or pg_df.empty or "Locus" not in pg_df.columns:
            fallback = [2, 3]
            return {
                "candidates": fallback,
                "candidate_source": "fallback_default",
                "max_observed_alleles": None,
                "mixture_locus_count": 0,
                "is_mixture": bool(self.results.get("is_mixture")),
                "headroom": 0,
                "auto_k_max": int(max_auto_k),
            }

        allele_counts = (
            pg_df.groupby("Locus")["Allele"].nunique()
            if "Allele" in pg_df.columns
            else pd.Series(dtype=int)
        )
        max_observed_alleles = int(allele_counts.max()) if not allele_counts.empty else 0
        mixture_loci = self.results.get("mixture_loci") or []
        mixture_locus_count = len(mixture_loci)
        is_mixture = bool(self.results.get("is_mixture")) or max_observed_alleles > 2

        lower_k = 2 if is_mixture else 1
        base_upper = max(lower_k, int(np.ceil(max(1, max_observed_alleles) / 2.0)))
        headroom = 1 if (is_mixture and max_observed_alleles >= 4) else 0
        upper_k = min(int(max_auto_k), base_upper + headroom)

        if upper_k <= lower_k:
            if lower_k == 1:
                upper_k = min(int(max_auto_k), 2)
            elif int(max_auto_k) >= lower_k + 1 and is_mixture:
                upper_k = lower_k + 1

        candidates = list(range(lower_k, max(lower_k, upper_k) + 1))
        return {
            "candidates": candidates,
            "candidate_source": "evidence_inferred",
            "max_observed_alleles": int(max_observed_alleles),
            "mixture_locus_count": int(mixture_locus_count),
            "is_mixture": bool(is_mixture),
            "headroom": int(headroom),
            "auto_k_max": int(max_auto_k),
        }


    ############################################
    # Utility to convert suspect genotype table
    ############################################
    def _suspect_long_dict(self, sp: pd.DataFrame) -> Dict[str, tuple]:
        sp = self._profile_to_long_frame(sp)

        out: Dict[str, tuple] = {}
        for locus, grp in sp.groupby("Locus"):
            alleles = list(dict.fromkeys(grp["Allele"].tolist()))
            if len(alleles) == 0:
                continue
            if len(alleles) == 1:
                out[locus] = (alleles[0], alleles[0])
            else:
                a1, a2 = sorted(alleles[:2])
                out[locus] = (a1, a2)
        return out


    ############################################
    # Mixture detection (original)
    ############################################
    def detect_mixture(self, het_balance_tol: float = 20.0, max_alleles_diploid: int = 2):
        mixture_loci = []
        for locus, grp in self.df.groupby("Locus"):
            k = grp["Allele"].nunique()
            if k > max_alleles_diploid:
                mixture_loci.append(locus)
                continue
            if k == 2:
                props = (
                    grp.groupby("Allele")["Proportion_pct"]
                       .sum()
                       .sort_values(ascending=False)
                       .values
                )
                if len(props) == 2 and abs(props[0] - props[1]) > het_balance_tol:
                    mixture_loci.append(locus)

        self.results["mixture_loci"] = sorted(set(mixture_loci))
        self.results["is_mixture"] = len(self.results["mixture_loci"]) > 0
        return self.results["mixture_loci"]


    ############################################
    # Contributor ratio (original)
    ############################################
    def estimate_contributor_ratio(self, robust: bool = True):
        ratios = []
        for locus, grp in self.df.groupby("Locus"):
            props = grp.groupby("Allele")["Proportion_pct"].sum().sort_values(ascending=False).values
            if len(props) >= 2 and props[1] > 0:
                ratios.append(props[0] / props[1])
        if not ratios:
            self.results["ratio"] = None
            return None
        est = np.median(ratios) if robust else np.mean(ratios)
        self.results["ratio"] = round(float(est), 2)
        return self.results["ratio"]


    ############################################
    # Population statistics (original)
    ############################################
    def compute_probabilities(
        self,
        allele_freqs: Optional[dict] = None,
        theta: float = 0.01,
        cpe_mode: str = "CPI",
        hyp: Hypotheses = Hypotheses(),
        uaf_db_size: Optional[int] = None,
    ):
        af = uaf_adjust(
            self._validated_allele_freqs(
                allele_freqs,
                analysis_df=self.df,
                context="population statistics",
            ),
            uaf_db_size,
        )
        rmp, cpi, lr = random_match_probability(self.df, af, theta=theta)

        alt_lr = None
        if hyp and hyp.defense and hyp.defense.lower() != "unrelated":
            logbf = 0.0
            for locus, g in self.df.groupby("Locus"):
                freqs = af.get(locus, {})
                alleles = (
                    g.groupby("Allele")["Proportion_pct"]
                     .sum()
                     .sort_values(ascending=False)
                     .index[:2].tolist()
                )
                a = str(alleles[0]) if alleles else None
                b = str(alleles[1]) if len(alleles) > 1 else a
                if not a:
                    continue
                prior_hp = kinship_genotype_prior(a, b, freqs, theta, "unrelated")
                prior_hd = kinship_genotype_prior(a, b, freqs, theta, hyp.defense)
                if prior_hp > 0 and prior_hd > 0:
                    logbf += np.log(prior_hp) - np.log(prior_hd)
            alt_lr = float(np.exp(logbf))

        self.results["RMP"] = rmp
        self.results["CPI"] = cpi
        self.results["LR"] = lr
        self.results["LR_proxy"] = lr
        self.results["lr_proxy"] = lr
        self.results["LR_method"] = "Deterministic mixture-only proxy LR (1/RMP)"
        self.results["LR_is_reference_specific"] = False
        self.results["lr_reference_specific"] = False
        self.results["likelihood_ratio_semantics"] = "mixture_proxy_not_reference_specific"
        self.results["population_backend"] = rust_backend_info()
        if alt_lr is not None:
            self.results["LR_altHd"] = alt_lr
            self.results["Hd_model"] = hyp.defense
        self.results["freq_source"] = "uploaded_json"
        if uaf_db_size:
            self.results["freq_uaf_db_size"] = uaf_db_size
        return self.results


    ############################################
    # ENHANCED PG
    ############################################
    def run_pg_enhanced(
        self,
        allele_freqs: Optional[dict],
        theta: float = 0.01,
        K: int | str = 2,
        # Sized to clear the split-R-hat convergence gate; shorter runs report
        # single-digit ESS and are flagged non-converged.
        iters: int = 30000,
        burn: int = 10000,
        thin: int = 5,
        frag_mode: str = "repeat10",
        bp_table: Optional[Dict[str, Dict[str, float]]] = None,
        seed: int = 1337,
        suspect_profile: Optional[pd.DataFrame] = None,
        auto_k_choices: Optional[list[int]] = None,
        chains: int = 4,
    ) -> dict:
        suspect_long = None
        if isinstance(suspect_profile, pd.DataFrame):
            suspect_long = self._suspect_long_dict(suspect_profile)

        pg_df = self._augment_pg_df_with_profile_alleles(self._pg_input_df(), suspect_long)
        resolved_freqs = self._validated_allele_freqs(
            allele_freqs,
            analysis_df=pg_df,
            context="enhanced probabilistic genotyping",
        )
        nobs = int(pg_df.shape[0])
        nloci = int(pg_df["Locus"].nunique()) if "Locus" in pg_df.columns else 0
        n_chains = max(1, min(int(chains), 8))

        def _fit_for_K(k_val: int, seed_val: int = seed) -> dict:
            cfg = PGConfig(
                K=int(k_val),
                iters=iters,
                burn=burn,
                thin=thin,
                theta=theta,
                seed=int(seed_val),
                frag_mode=frag_mode,
                bp_table=bp_table,
            )

            pg = ProbabilisticGenotyper(pg_df, resolved_freqs, cfg)
            return pg.fit(suspect_long=suspect_long)

        if str(K).strip().lower() == "auto":
            if auto_k_choices is None:
                auto_k_metadata = self._infer_auto_k_choices(pg_df)
                candidates = auto_k_metadata["candidates"]
            else:
                candidates = sorted({int(k) for k in auto_k_choices if int(k) >= 1})
                auto_k_metadata = {
                    "candidates": candidates,
                    "candidate_source": "user_supplied",
                    "max_observed_alleles": None,
                    "mixture_locus_count": int(len(self.results.get("mixture_loci") or [])),
                    "is_mixture": bool(self.results.get("is_mixture")),
                    "headroom": 0,
                    "auto_k_max": max(candidates) if candidates else None,
                }

            if not candidates:
                raise ValueError("auto_k_choices must contain at least one positive K value")

            scored_candidates = []
            best_out = None
            best_bic = None
            best_loglik = None
            candidate_errors = []

            for kk in candidates:
                try:
                    candidate_out = _fit_for_K(kk)
                    metrics = self._pg_model_selection_metrics(candidate_out, kk, nobs, nloci)
                    bic_proxy = metrics.get("bic_proxy")
                    loglik_proxy = metrics.get("logL_proxy")
                    metrics["status"] = "ok"
                    scored_candidates.append(metrics)

                    should_select = False
                    if best_out is None:
                        should_select = True
                    elif bic_proxy is not None:
                        if best_bic is None or bic_proxy < best_bic - 1e-9:
                            should_select = True
                        elif best_bic is not None and abs(bic_proxy - best_bic) <= 1e-9:
                            if loglik_proxy is not None and (best_loglik is None or loglik_proxy > best_loglik):
                                should_select = True
                    elif best_bic is None and loglik_proxy is not None and (best_loglik is None or loglik_proxy > best_loglik):
                        should_select = True

                    if should_select:
                        best_bic = bic_proxy
                        best_loglik = loglik_proxy
                        best_out = candidate_out
                except Exception as exc:
                    candidate_errors.append(f"K={kk}: {exc}")
                    scored_candidates.append(
                        {
                            "K": int(kk),
                            "status": "failed",
                            "error": str(exc),
                            "bic_proxy": None,
                            "logL_proxy": None,
                            "loglik_source": None,
                            "num_params_approx": None,
                        }
                    )

            if best_out is None:
                error_detail = "; ".join(candidate_errors) if candidate_errors else "all candidate fits failed"
                raise ValueError(f"Auto-K selection failed because {error_detail}")

            out = best_out
            out["selection_mode"] = "auto"
            out["K_requested"] = "auto"
            out["model_selection"] = {
                "criterion": "approx_bic_on_retained_loglik_lower_is_better",
                "candidates": scored_candidates,
                "selected_K": int(out.get("K", candidates[0])),
                "candidate_Ks": candidates,
                "candidate_source": auto_k_metadata.get("candidate_source"),
                "max_observed_alleles": auto_k_metadata.get("max_observed_alleles"),
                "mixture_locus_count": auto_k_metadata.get("mixture_locus_count"),
                "is_mixture": auto_k_metadata.get("is_mixture"),
                "headroom": auto_k_metadata.get("headroom"),
                "auto_k_max": auto_k_metadata.get("auto_k_max"),
            }
        else:
            fixed_k = int(K)
            out = _fit_for_K(fixed_k)
            metrics = self._pg_model_selection_metrics(out, fixed_k, nobs, nloci)
            out["selection_mode"] = "fixed"
            out["K_requested"] = fixed_k
            out["model_selection"] = {
                "criterion": "fixed",
                "candidates": [metrics],
                "selected_K": fixed_k,
            }

        # --------------------------------------------------------------
        # Multi-chain pooling: run additional independent chains at the
        # selected K (distinct seeds), then pool draws and compute split
        # R-hat / ESS convergence diagnostics. This tightens credible
        # intervals (precision) and flags non-convergence (specificity).
        # The first chain reused here is the seed chain already computed.
        # --------------------------------------------------------------
        selected_k = int(out.get("K", 2))
        chain_outputs = [out]
        chain_errors = []
        for chain_index in range(1, n_chains):
            try:
                chain_outputs.append(_fit_for_K(selected_k, seed + chain_index))
            except Exception as exc:
                chain_errors.append(f"chain {chain_index}: {exc}")

        out = combine_mcmc_chains(chain_outputs)
        if chain_errors:
            out["convergence"]["chain_errors"] = chain_errors

        self.results["pg_enhanced"] = out
        self.results["pg_enhanced"]["freq_source"] = "uploaded_json"
        self.results["pg_enhanced"]["compute_backend"] = rust_backend_info()
        self.results["contributors"] = int(self.results["pg_enhanced"].get("K", 2))
        self.n_contributors = self.results["contributors"]

        return self.results["pg_enhanced"]


    ############################################
    # NEW: Grid PG
    ############################################
    def run_grid_pg(
        self,
        allele_freqs: dict,
        frag_mode: str = "repeat10",
        bp_table: Optional[Dict[str, Dict[str, float]]] = None,
        grid_rho=None,
        grid_d=None,
        grid_rin=None,
        grid_delta=None,
        kappa: float = 15.0,
        refine: bool = True,
    ):
        # Default grids
        if grid_rho is None:
            grid_rho = [0.0, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30]
        if grid_d is None:
            grid_d = [0.0, 0.05, 0.10, 0.20, 0.30, 0.40]
        if grid_rin is None:
            grid_rin = [0.00, 0.02, 0.04, 0.06, 0.08, 0.10]
        if grid_delta is None:
            grid_delta = [0.000, 0.005, 0.010, 0.015, 0.020]

        pg_df = self._pg_input_df()
        resolved_freqs = self._validated_allele_freqs(
            allele_freqs,
            analysis_df=pg_df,
            context="grid probabilistic genotyping",
        )
        tmp_pg = ProbabilisticGenotyper(
            pg_df,
            resolved_freqs,
            PGConfig(frag_mode=frag_mode, bp_table=bp_table)
        )
        locus_obs = tmp_pg.obs

        # Stage 1: coarse grid.
        coarse_results = run_grid_pg(
            locus_obs=locus_obs,
            frag_mode=frag_mode,
            bp_table=bp_table,
            grid_rho=grid_rho,
            grid_d=grid_d,
            grid_rin=grid_rin,
            grid_delta=grid_delta,
            kappa=kappa,
        )

        grid_results = coarse_results
        refined_stage = False
        refined_axes = None

        # Stage 2: adaptively refine around the posterior mode for higher
        # precision, then merge with the coarse grid so global support is kept.
        axis_inputs = {
            "rho": grid_rho,
            "d": grid_d,
            "r_in": grid_rin,
            "delta": grid_delta,
        }
        if refine and all(len({float(v) for v in axis_inputs[a]}) >= 2 for a in axis_inputs):
            try:
                fine_rho = refine_axis(grid_rho, aggregate_best_value(coarse_results, "rho"))
                fine_d = refine_axis(grid_d, aggregate_best_value(coarse_results, "d"))
                fine_rin = refine_axis(grid_rin, aggregate_best_value(coarse_results, "r_in"))
                fine_delta = refine_axis(grid_delta, aggregate_best_value(coarse_results, "delta"))
                fine_results = run_grid_pg(
                    locus_obs=locus_obs,
                    frag_mode=frag_mode,
                    bp_table=bp_table,
                    grid_rho=fine_rho,
                    grid_d=fine_d,
                    grid_rin=fine_rin,
                    grid_delta=fine_delta,
                    kappa=kappa,
                )
                grid_results = merge_grid_stages(coarse_results, fine_results)
                refined_stage = True
                refined_axes = {
                    "rho": fine_rho,
                    "d": fine_d,
                    "r_in": fine_rin,
                    "delta": fine_delta,
                }
            except Exception:
                grid_results = coarse_results  # fall back to coarse on any refine error

        self.results["grid_pg"] = grid_results
        self.results["grid_pg_summary"] = summarize_grid(grid_results)
        self.results["grid_pg_meta"] = {
            "refined": refined_stage,
            "kappa": kappa,
            "coarse_axes": {"rho": grid_rho, "d": grid_d, "r_in": grid_rin, "delta": grid_delta},
            "refined_axes": refined_axes,
        }
        self.results["grid_pg_backend"] = rust_backend_info()
        return grid_results


    ############################################
    # NEW: Advanced descriptive interpretation
    ############################################
    def compute_advanced_interpretation(
        self,
        allele_freqs: Optional[dict] = None,
        bp_table: Optional[Dict[str, Dict[str, float]]] = None,
        bp_per_repeat: float = 10.0,
    ) -> Dict[str, Any]:
        """
        Run the deterministic advanced-interpretation suite (NOC, mixture
        proportion, per-locus diagnostics, degradation, complexity, CPE) over the
        QC-filtered mixture. Stored under results["advanced_interpretation"].
        """
        result = compute_advanced_interpretation(
            self.df,
            allele_freqs=allele_freqs,
            bp_table=bp_table,
            bp_per_repeat=bp_per_repeat,
        )
        self.results["advanced_interpretation"] = result
        return result

    ############################################
    # Suspect comparison (original)
    ############################################
    def compare_to_suspect(self, suspect_profile: pd.DataFrame):
        suspect_profile = self._profile_to_long_frame(suspect_profile)

        comparison = []
        for locus, grp in self.df.groupby("Locus"):
            suspect_alleles = list(
                suspect_profile.loc[suspect_profile["Locus"] == locus, "Allele"]
            )
            mix_alleles = list(grp["Allele"])
            shared = len(set(suspect_alleles) & set(mix_alleles))
            match_ratio = shared / len(suspect_alleles) if suspect_alleles else 0.0
            comparison.append({"Locus": locus, "MatchRatio": match_ratio})

        comparison_df = pd.DataFrame(comparison)
        self.results["comparison"] = comparison_df
        return comparison_df
    ############################################
    # Final export (unchanged)
    ############################################
    def export_results(self) -> Dict[str, Any]:
        return self.results
