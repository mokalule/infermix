"""
QC normalization and filtering rules for InferMix.

Author: Moses Kalule

This module standardizes review columns and defines which rows are visible to
summary views versus probabilistic genotyping workflows.
"""
from __future__ import annotations

from typing import Optional

import pandas as pd

__author__ = "Moses Kalule"


_REVIEW_COLUMN_ALIASES = {
    "qc_review",
    "qc_decision",
    "review_status",
    "qc_status",
    "reviewed_qc",
    "analyst_review",
    "peak_review",
    "artifact_review",
    "artifact_status",
}

_SUMMARY_VISIBLE_FLAGS = {"", "pass", "imbalance", "ok"}
_PG_VISIBLE_FLAGS = _SUMMARY_VISIBLE_FLAGS | {"stutter", "ngstutter"}

_REVIEW_INCLUDE_VALUES = {
    "include",
    "keep",
    "retain",
    "use",
    "accept",
    "accepted",
    "reviewedinclude",
}

_REVIEW_EXCLUDE_VALUES = {
    "exclude",
    "drop",
    "remove",
    "reject",
    "filtered",
    "confirmedartifact",
    "confirmedstutter",
    "confirmedngstutter",
}


def _stdkey(value) -> str:
    text = str(value or "").strip().lower()
    for old, new in (("-", "_"), (" ", "_"), ("/", "_")):
        text = text.replace(old, new)
    while "__" in text:
        text = text.replace("__", "_")
    return text.strip("_")


def _norm_flag(value) -> str:
    return _stdkey(value).replace("_", "")


def standardize_qc_columns(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    rename_map = {}

    if "QC_Flag" in out.columns and "QC Flag" not in out.columns:
        rename_map["QC_Flag"] = "QC Flag"

    review_col = get_qc_review_column(out)
    if review_col and review_col != "QC Review":
        rename_map[review_col] = "QC Review"

    if rename_map:
        out = out.rename(columns=rename_map)
    return out


def get_qc_review_column(df: pd.DataFrame) -> Optional[str]:
    for col in df.columns:
        if _stdkey(col) in _REVIEW_COLUMN_ALIASES:
            return col
    return None


def _review_decision(value) -> Optional[str]:
    token = _norm_flag(value)
    if token in _REVIEW_INCLUDE_VALUES:
        return "include"
    if token in _REVIEW_EXCLUDE_VALUES:
        return "exclude"
    return None


def _is_stutter_flag(value) -> bool:
    return _norm_flag(value) in {"stutter", "ngstutter"}


def apply_summary_qc_filter(
    df: pd.DataFrame,
    include_artifacts: bool = False,
) -> pd.DataFrame:
    out = standardize_qc_columns(df)
    if include_artifacts:
        return out.copy()

    qc_flags = out["QC Flag"] if "QC Flag" in out.columns else pd.Series("Pass", index=out.index)
    review_col = get_qc_review_column(out)
    reviews = (
        out[review_col].map(_review_decision)
        if review_col
        else pd.Series(index=out.index, dtype=object)
    )

    mask = qc_flags.fillna("Pass").map(lambda v: _norm_flag(v) in _SUMMARY_VISIBLE_FLAGS)
    mask |= reviews.eq("include")
    mask &= ~reviews.eq("exclude")
    return out.loc[mask].copy()


def apply_pg_qc_filter(df: pd.DataFrame) -> pd.DataFrame:
    out = standardize_qc_columns(df)
    qc_flags = out["QC Flag"] if "QC Flag" in out.columns else pd.Series("Pass", index=out.index)
    review_col = get_qc_review_column(out)
    reviews = (
        out[review_col].map(_review_decision)
        if review_col
        else pd.Series(index=out.index, dtype=object)
    )

    mask = qc_flags.fillna("Pass").map(lambda v: _norm_flag(v) in _PG_VISIBLE_FLAGS)
    mask |= reviews.eq("include")
    mask &= ~reviews.eq("exclude")
    return out.loc[mask].copy()


def describe_qc_policy(df: pd.DataFrame) -> dict:
    standardized = standardize_qc_columns(df)
    return {
        "review_column": get_qc_review_column(standardized),
        "summary_visible_flags": sorted(_SUMMARY_VISIBLE_FLAGS),
        "pg_visible_flags": sorted(_PG_VISIBLE_FLAGS),
        "review_include_values": sorted(_REVIEW_INCLUDE_VALUES),
        "review_exclude_values": sorted(_REVIEW_EXCLUDE_VALUES),
        "raw_rows": int(len(standardized)),
        "summary_rows": int(len(apply_summary_qc_filter(standardized))),
        "pg_rows": int(len(apply_pg_qc_filter(standardized))),
    }
