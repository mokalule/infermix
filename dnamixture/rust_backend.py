"""
Compiled Rust backend loader for InferMix.

Author: Moses Kalule

This module centralizes backend import, feature discovery, and hard-fail behavior
for analytical code paths that require the dnamixture_rust extension module.
"""
from __future__ import annotations

import os
from functools import lru_cache
from typing import Any, Dict, Optional

__author__ = "Moses Kalule"


_DISABLE_ENV = "DNAMIXTURE_RUST_DISABLE"
_FEATURE_NAMES = (
    "compute_bp_length",
    "gamma_loglik",
    "genotype_indicator",
    "genotype_copy_number",
    "stutter_matrix",
    "prepare_pg_observations",
    "random_match_probability",
    "run_grid_pg",
    "prior_any_contributor_match",
    "pg_locus_state",
    "run_pg_fit_json",
)


class RustBackendUnavailableError(RuntimeError):
    pass


def _is_disabled() -> bool:
    raw = str(os.environ.get(_DISABLE_ENV, "")).strip().lower()
    return raw in {"1", "true", "yes", "on"}


@lru_cache(maxsize=1)
def _load_backend() -> tuple[Optional[Any], Optional[str]]:
    if _is_disabled():
        return None, f"disabled by {_DISABLE_ENV}"

    try:
        import dnamixture_rust as backend
    except Exception as exc:
        return None, str(exc)

    return backend, None


def rust_backend() -> Optional[Any]:
    backend, _ = _load_backend()
    return backend


def require_rust_backend(*required_features: str) -> Any:
    backend, import_error = _load_backend()
    if backend is None:
        detail = import_error or "dnamixture_rust could not be imported"
        raise RustBackendUnavailableError(
            "The compiled Rust backend is required because the legacy Python engines "
            f"have been removed. Backend load failed: {detail}"
        )

    missing = [name for name in required_features if not hasattr(backend, name)]
    if missing:
        raise RustBackendUnavailableError(
            "The compiled Rust backend is missing required features: "
            + ", ".join(sorted(missing))
        )

    return backend


def reset_rust_backend_cache() -> None:
    _load_backend.cache_clear()


def rust_backend_info() -> Dict[str, Any]:
    backend, import_error = _load_backend()
    features = {
        name: bool(backend is not None and hasattr(backend, name))
        for name in _FEATURE_NAMES
    }
    return {
        "enabled": backend is not None,
        "module": getattr(backend, "__name__", None) if backend is not None else None,
        "version": getattr(backend, "__version__", None) if backend is not None else None,
        "disabled_via_env": _is_disabled(),
        "import_error": import_error,
        "features": features,
    }
