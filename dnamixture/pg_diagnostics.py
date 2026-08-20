"""
MCMC convergence diagnostics and multi-chain pooling for InferMix.

Author: Moses Kalule

The Rust PG engine runs one Metropolis-within-Gibbs chain and returns the full
per-draw trace for every global parameter. To improve the *precision* and
*specificity* of the enhanced-PG estimates this module:

- runs the diagnostics across several independent chains,
- computes split-R-hat (Gelman-Rubin) and effective sample size (ESS, Stan-style
  with Geyer initial-positive-sequence truncation) per global parameter,
- pools the chains so posterior summaries and histograms use every retained draw,
  tightening credible intervals,
- reports a convergence verdict so non-converged fits can be flagged rather than
  reported as if precise.
"""
from __future__ import annotations

import math
from typing import Any, Dict, List, Optional

import numpy as np

__author__ = "Moses Kalule"


# Global scalar parameters carried as full per-draw traces by the Rust engine.
PARAM_KEYS = ["s", "d", "r_in", "rho", "delta", "kappa", "beta_cov", "beta_len", "loglik"]


def _ci(values: List[float]) -> Dict[str, Optional[float]]:
    arr = np.asarray([v for v in values if v is not None and math.isfinite(float(v))], dtype=float)
    if arr.size == 0:
        return {"q05": None, "q50": None, "q95": None, "mean": None}
    return {
        "q05": float(np.percentile(arr, 5)),
        "q50": float(np.percentile(arr, 50)),
        "q95": float(np.percentile(arr, 95)),
        "mean": float(np.mean(arr)),
    }


def split_rhat(chains: List[List[float]]) -> Optional[float]:
    """Stan-style split-R-hat: split each chain in half before comparing."""
    arrays = [np.asarray(c, dtype=float) for c in chains if c is not None and len(c) >= 4]
    split = []
    for c in arrays:
        h = len(c) // 2
        split.append(c[:h])
        split.append(c[h : 2 * h])
    split = [c for c in split if len(c) >= 2]
    m = len(split)
    if m < 2:
        return None
    n = min(len(c) for c in split)
    if n < 2:
        return None
    split = [c[:n] for c in split]
    means = np.array([c.mean() for c in split])
    variances = np.array([c.var(ddof=1) for c in split])
    W = float(variances.mean())
    if W <= 0:
        return None
    B = float(n * means.var(ddof=1))
    var_hat = ((n - 1) / n) * W + B / n
    return float(math.sqrt(max(var_hat, 0.0) / W))


def effective_sample_size(chains: List[List[float]]) -> Optional[float]:
    """
    Multi-chain ESS using the autocovariance estimator with Geyer's
    initial-positive-sequence truncation (Stan formulation). Works for a single
    chain too (falls back to within-chain variance).
    """
    arrays = [np.asarray(c, dtype=float) for c in chains if c is not None and len(c) >= 8]
    m = len(arrays)
    if m < 1:
        return None
    n = min(len(c) for c in arrays)
    if n < 8:
        return None
    arrays = [c[:n] for c in arrays]

    chain_means = np.array([c.mean() for c in arrays])
    within_vars = np.array([c.var(ddof=1) for c in arrays])
    W = float(within_vars.mean())
    if W <= 0:
        return None
    if m > 1:
        B = float(n * chain_means.var(ddof=1))
        var_plus = ((n - 1) / n) * W + B / n
    else:
        var_plus = W
    if var_plus <= 0:
        return None

    def _acov(x: np.ndarray, lag: int) -> float:
        xm = x.mean()
        return float(np.sum((x[: n - lag] - xm) * (x[lag:] - xm)) / n)

    rho = np.zeros(n)
    for t in range(1, n):
        acov_t = float(np.mean([_acov(c, t) for c in arrays]))
        rho[t] = 1.0 - (W - acov_t) / var_plus

    # Geyer initial positive sequence: sum paired autocorrelations while positive.
    tau = 1.0
    t = 1
    while t + 1 < n:
        pair = rho[t] + rho[t + 1]
        if pair <= 0:
            break
        tau += 2.0 * pair
        t += 2
    ess = (m * n) / tau if tau > 0 else float(m * n)
    return float(max(1.0, min(ess, float(m * n))))


def _pool_weights(chains: List[Dict[str, Any]], out: Dict[str, Any]) -> None:
    """Average contributor weights across chains (chains are weight-sorted, so
    C1..CK align), tightening the point estimate."""
    wm_list = [c.get("weights_mean") for c in chains if isinstance(c.get("weights_mean"), list) and c.get("weights_mean")]
    if len(wm_list) < 2:
        return
    lengths = {len(w) for w in wm_list}
    if len(lengths) != 1:
        return
    k = lengths.pop()
    out["weights_mean"] = [float(np.mean([w[i] for w in wm_list])) for i in range(k)]

    wci_list = [
        c.get("weights_ci")
        for c in chains
        if isinstance(c.get("weights_ci"), list) and len(c.get("weights_ci")) == k
    ]
    if len(wci_list) >= 2:
        merged = []
        for i in range(k):
            qs: Dict[str, Optional[float]] = {}
            for q in ("q05", "q50", "q95"):
                vals = [
                    wci[i].get(q)
                    for wci in wci_list
                    if isinstance(wci[i], dict) and wci[i].get(q) is not None
                ]
                qs[q] = float(np.mean(vals)) if vals else None
            merged.append(qs)
        out["weights_ci"] = merged


def combine_mcmc_chains(
    chain_outputs: List[Dict[str, Any]],
    *,
    rhat_threshold: float = 1.05,
    ess_threshold: float = 400.0,
) -> Dict[str, Any]:
    """
    Pool independent chains into the primary chain's result dict and attach a
    `convergence` block. The primary chain (index 0) is augmented in place: its
    trace, CIs, posterior-sample arrays, and contributor weights are replaced
    with pooled values so all downstream summaries gain precision.
    """
    chains = [c for c in chain_outputs if isinstance(c, dict)]
    if not chains:
        raise ValueError("combine_mcmc_chains requires at least one chain result")

    out = chains[0]
    n_chains = len(chains)
    diagnostics: Dict[str, Any] = {}
    rhats: List[float] = []
    esss: List[float] = []

    # Record per-chain retained-draw counts BEFORE pooling. The pooling loop below
    # replaces chains[0]'s traces in place (`out is chains[0]`), so reading these
    # afterwards would report the pooled length as chain 0's own draw count.
    draws_per_chain: List[int] = []
    for c in chains:
        trace = c.get("trace") or {}
        arr = trace.get("loglik_mean") or trace.get("s_mean") or []
        draws_per_chain.append(len(arr) if isinstance(arr, list) else 0)

    for param in PARAM_KEYS:
        per_chain: List[List[float]] = []
        for c in chains:
            trace = c.get("trace") or {}
            arr = trace.get(f"{param}_mean")
            if isinstance(arr, list) and arr:
                per_chain.append([float(x) for x in arr])
        if not per_chain:
            continue

        rhat = split_rhat(per_chain) if n_chains > 1 else None
        ess = effective_sample_size(per_chain)
        diagnostics[param] = {
            "rhat": rhat,
            "ess": ess,
            "n_draws": int(sum(len(a) for a in per_chain)),
        }
        if rhat is not None and math.isfinite(rhat):
            rhats.append(rhat)
        if ess is not None and math.isfinite(ess):
            esss.append(ess)

        pooled = [x for a in per_chain for x in a]
        trace = out.setdefault("trace", {})
        trace[f"{param}_mean"] = pooled
        trace[f"{param}_ci"] = _ci(pooled)
        if param in ("s", "d", "r_in", "rho", "delta", "kappa", "beta_cov", "beta_len"):
            ps = out.setdefault("posterior_samples", {})
            ps[param] = pooled

    _pool_weights(chains, out)

    max_rhat = max(rhats) if rhats else None
    min_ess = min(esss) if esss else None
    if n_chains < 2:
        converged: Optional[bool] = None
    else:
        converged = bool(
            max_rhat is not None
            and max_rhat <= rhat_threshold
            and (min_ess is None or min_ess >= ess_threshold)
        )

    out["convergence"] = {
        "n_chains": n_chains,
        "draws_per_chain": draws_per_chain,
        "total_draws": int(sum(draws_per_chain)),
        "parameters": diagnostics,
        "max_rhat": max_rhat,
        "min_ess": min_ess,
        "rhat_threshold": rhat_threshold,
        "ess_threshold": ess_threshold,
        "converged": converged,
        "criterion": (
            f"split-R-hat <= {rhat_threshold:g} and ESS >= {ess_threshold:g} across all chains"
        ),
    }
    return out
