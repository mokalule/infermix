"""
InferMix web server.

Author: Moses Kalule

This module provides the upload-only Flask and Socket.IO application used to:
- accept mixture, reference, and allele-frequency uploads
- coordinate deterministic and probabilistic DNA mixture analysis
- expose plotting, reporting, deconvolution, export, session, and health endpoints
- stream detailed progress updates to the browser during long-running analyses
"""
from __future__ import annotations
# ============================
# 1. EVENTLET MUST BE FIRST
# ============================

# -----------------------------------------------------------
# FIX: Add parent folder so dnamixture can be imported
# -----------------------------------------------------------
import sys
import os
sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))

# ============================
# 2. FLASK + SOCKETIO IMPORTS
# ============================
from flask import Flask, request, jsonify, send_file, send_from_directory
from flask_socketio import SocketIO, emit

# ============================
# 3. OTHER LIBRARIES
# ============================
import io
import os
import json
import math
import re
import time
from pathlib import Path
from typing import List, Optional
from urllib.parse import urlsplit
import numpy as np
import pandas as pd
from werkzeug.exceptions import BadRequest, RequestEntityTooLarge, UnsupportedMediaType
from werkzeug.utils import secure_filename

# ============================
# 4. INTERNAL IMPORTS
# ============================
from dnamixture.mixture_analysis import DNAMixtureAnalyzer, Hypotheses
from dnamixture.advanced_interpretation import deterministic_deconvolution
from dnamixture.frequency_utils import (
    assess_frequency_coverage,
    build_frequency_coverage_warnings,
    filter_profile_to_supported_loci,
)
from dnamixture.qc_policy import apply_summary_qc_filter
from dnamixture.r_plot_renderer import (
    RPlotRendererError,
    R_PLOT_COLORS,
    default_dimensions,
    render_plot_png,
)
from dnamixture.report_generator import generate_report

__author__ = "Moses Kalule"

APP_DIR = os.path.dirname(os.path.abspath(__file__))
SESSION_STATE_PATH = os.path.join(APP_DIR, "session_state.json")
STATIC_DIR = os.path.join(APP_DIR, "static")
TEMPLATES_DIR = os.path.join(STATIC_DIR, "templates")
TEMPLATE_FILES = {
    "mixture": "mixture_template.csv",
    "reference": "reference_template.csv",
    "frequency": "frequency_template.json",
}
PROGRESS_STEP_METADATA = {
    "initialize": {
        "title": "Initialize Analysis",
        "description": "Prepare the request context and confirm the analysis workflow is ready to start.",
    },
    "mixture_input": {
        "title": "Load Mixture File",
        "description": "Read the uploaded mixture table and normalize required columns for analysis.",
    },
    "reference_input": {
        "title": "Process Reference Profile",
        "description": "Read the uploaded reference profile when provided and prepare direct comparison inputs.",
    },
    "frequency_input": {
        "title": "Load Frequency Data",
        "description": "Read and normalize the uploaded allele frequency JSON used for LR and PG calculations.",
    },
    "frequency_validation": {
        "title": "Validate Frequency Coverage",
        "description": "Confirm the uploaded frequency data covers all mixture and reference alleles required for analysis.",
    },
    "basic_analysis": {
        "title": "Analyze Mixture Basics",
        "description": "Detect mixture characteristics and estimate the contributor ratio from the uploaded evidence.",
    },
    "population_statistics": {
        "title": "Compute Population Statistics",
        "description": "Compute RMP, CPI, deterministic LR proxy, and reference-comparison support values.",
    },
    "enhanced_pg": {
        "title": "Run Enhanced PG",
        "description": "Run the Rust-backed enhanced probabilistic genotyping engine when requested.",
    },
    "grid_pg": {
        "title": "Run Grid PG",
        "description": "Evaluate the configured grid of PG parameters across the uploaded loci when requested.",
    },
    "finalize": {
        "title": "Finalize Results",
        "description": "Assemble the final JSON payload, summaries, and frontend-ready result sections.",
    },
    "error": {
        "title": "Analysis Error",
        "description": "The analysis stopped because a validation or processing error occurred.",
    },
}


def _socketio_cors_allowed_origins():
    raw = (os.environ.get("SOCKETIO_CORS_ALLOWED_ORIGINS") or "").strip()
    if not raw:
        return None
    if raw == "*":
        return "*"
    origins = [item.strip() for item in raw.split(",") if item.strip()]
    return origins or None


_socketio_kwargs = {}
_socketio_cors = _socketio_cors_allowed_origins()
if _socketio_cors is not None:
    _socketio_kwargs["cors_allowed_origins"] = _socketio_cors

PLOT_COLORS = dict(R_PLOT_COLORS)
DEFAULT_MAX_CONTENT_LENGTH = int(os.environ.get("DNAMIXTURE_MAX_CONTENT_LENGTH", 25 * 1024 * 1024))
MAX_JSON_BODY_BYTES = int(os.environ.get("DNAMIXTURE_MAX_JSON_BYTES", 8 * 1024 * 1024))
MAX_SESSION_BODY_BYTES = int(os.environ.get("DNAMIXTURE_MAX_SESSION_BYTES", 8 * 1024 * 1024))
MAX_TABLE_ROWS = int(os.environ.get("DNAMIXTURE_MAX_TABLE_ROWS", 50000))
MAX_GRID_VALUES_PER_AXIS = int(os.environ.get("DNAMIXTURE_MAX_GRID_VALUES_PER_AXIS", 16))
MAX_GRID_POINTS_PER_LOCUS = int(os.environ.get("DNAMIXTURE_MAX_GRID_POINTS_PER_LOCUS", 4096))
MAX_BP_TABLE_JSON_CHARS = int(os.environ.get("DNAMIXTURE_MAX_BP_TABLE_JSON_CHARS", 1_000_000))
MIN_PLOT_DIMENSION = int(os.environ.get("DNAMIXTURE_MIN_PLOT_DIMENSION", 240))
MAX_PLOT_DIMENSION = int(os.environ.get("DNAMIXTURE_MAX_PLOT_DIMENSION", 2400))
ALLOWED_TABLE_EXTENSIONS = {".csv", ".xlsx"}
ALLOWED_FREQUENCY_EXTENSIONS = {".json"}
ALLOWED_FRAGMENT_MODES = {"repeat10", "custom"}
HTML_CONTENT_SECURITY_POLICY = "; ".join(
    [
        "default-src 'self'",
        "script-src 'self' 'unsafe-inline' https://cdn.jsdelivr.net https://cdnjs.cloudflare.com",
        "style-src 'self' 'unsafe-inline' https://cdn.jsdelivr.net https://cdnjs.cloudflare.com",
        "img-src 'self' data: blob:",
        "font-src 'self' data: https://cdnjs.cloudflare.com",
        "connect-src 'self' ws: wss:",
        "object-src 'none'",
        "base-uri 'self'",
        "frame-ancestors 'none'",
        "form-action 'self'",
    ]
)
API_CONTENT_SECURITY_POLICY = "default-src 'none'; frame-ancestors 'none'; base-uri 'none'"

# ============================
# 6. FLASK APP INITIALIZATION
# ============================
app = Flask(__name__, static_folder=STATIC_DIR, static_url_path='')
app.config["MAX_CONTENT_LENGTH"] = DEFAULT_MAX_CONTENT_LENGTH
socketio = SocketIO(app, **_socketio_kwargs)

###############################################################################
# 1. BASIC UTILITIES
###############################################################################

def _stdkey(s: str) -> str:
    """Convert 'Proportion %' → 'proportion'."""
    return re.sub(r"\s+", "_", str(s).strip()).lower()

def _parse_percent_value(v):
    """Parse values like '45.0%' or '45.0' into float."""
    if pd.isna(v):
        return np.nan
    s = str(v).strip()
    if s.endswith("%"):
        s = s[:-1]
    try:
        return float(s)
    except:
        return np.nan

def _safe_num(x):
    """Convert inf/NaN to None for JSON-safe output."""
    try:
        f = float(x)
        return f if math.isfinite(f) else None
    except:
        return None

def _safe_int(x, default):
    try:
        return int(x)
    except Exception:
        return default


def _request_content_length() -> int:
    try:
        return int(request.content_length or 0)
    except Exception:
        return 0


def _safe_upload_filename(file_storage, default_name: str = "upload") -> str:
    raw_name = str(getattr(file_storage, "filename", "") or "").strip()
    cleaned = secure_filename(raw_name)
    return cleaned or default_name


def _validate_upload_file(file_storage, *, label: str, allowed_extensions: set[str]) -> str:
    if file_storage is None or not getattr(file_storage, "filename", None):
        raise ValueError(f"No {label.lower()} file uploaded")
    filename = _safe_upload_filename(file_storage, f"{label.lower().replace(' ', '_')}.bin")
    suffix = Path(filename).suffix.lower()
    if suffix not in allowed_extensions:
        allowed_text = ", ".join(sorted(allowed_extensions))
        raise ValueError(f"{label} file type not supported. Allowed extensions: {allowed_text}.")
    return filename


def _require_json_payload(*, max_bytes: int = MAX_JSON_BODY_BYTES) -> dict:
    content_length = _request_content_length()
    if content_length and content_length > max_bytes:
        raise RequestEntityTooLarge(
            description=f"JSON payload exceeds the maximum allowed size of {max_bytes} bytes."
        )
    if not request.is_json:
        raise UnsupportedMediaType(description="Request body must use application/json.")
    try:
        payload = request.get_json(silent=False, cache=False)
    except BadRequest as exc:
        raise BadRequest(description="Malformed JSON body.") from exc
    if not isinstance(payload, dict):
        raise BadRequest(description="JSON body must be an object.")
    return payload


def _require_json_table_rows(table, *, label: str) -> list:
    if not isinstance(table, list):
        raise BadRequest(description=f"{label} must be provided as a JSON array.")
    if len(table) > MAX_TABLE_ROWS:
        raise RequestEntityTooLarge(
            description=f"{label} exceeds the maximum allowed size of {MAX_TABLE_ROWS} rows."
        )
    return table


def _normalize_numeric_grid(
    values,
    *,
    label: str,
    min_value: Optional[float] = None,
    max_value: Optional[float] = None,
):
    if values is None:
        return None
    if not isinstance(values, list):
        raise ValueError(f"{label} grid must be provided as a JSON list.")
    if len(values) > MAX_GRID_VALUES_PER_AXIS:
        raise ValueError(
            f"{label} grid exceeds the maximum of {MAX_GRID_VALUES_PER_AXIS} values per axis."
        )

    normalized = []
    for item in values:
        try:
            numeric = float(item)
        except Exception as exc:
            raise ValueError(f"{label} grid contains a non-numeric value.") from exc
        if not math.isfinite(numeric):
            raise ValueError(f"{label} grid contains a non-finite value.")
        if min_value is not None and numeric < min_value:
            raise ValueError(f"{label} grid values must be >= {min_value}.")
        if max_value is not None and numeric > max_value:
            raise ValueError(f"{label} grid values must be <= {max_value}.")
        normalized.append(float(numeric))
    return normalized


def _ensure_grid_budget(*grid_axes):
    sizes = [len(axis) for axis in grid_axes if isinstance(axis, list) and axis]
    if not sizes:
        return
    points = 1
    for size in sizes:
        points *= size
    if points > MAX_GRID_POINTS_PER_LOCUS:
        raise ValueError(
            "Grid configuration is too large. Reduce the number of values in each grid axis."
        )


def _sanitize_plot_dimension(value, default: int) -> int:
    numeric = _safe_int(value, default)
    if numeric is None:
        numeric = default
    return max(MIN_PLOT_DIMENSION, min(MAX_PLOT_DIMENSION, int(numeric)))


def _sanitize_excel_value(value):
    if isinstance(value, str):
        stripped = value.lstrip()
        if stripped.startswith(("=", "+", "-", "@")):
            return "'" + value
    return value


def _sanitize_excel_export_frame(df: pd.DataFrame) -> pd.DataFrame:
    sanitized = df.copy()
    for column in sanitized.columns:
        if sanitized[column].dtype == object:
            sanitized[column] = sanitized[column].map(_sanitize_excel_value)
    sanitized.columns = [_sanitize_excel_value(str(column)) for column in sanitized.columns]
    return sanitized


def _same_origin(origin: str) -> bool:
    try:
        request_origin = urlsplit(origin)
        host_origin = urlsplit(request.host_url)
    except Exception:
        return False

    if request_origin.scheme not in {"http", "https"}:
        return False

    def _port(parts):
        if parts.port is not None:
            return parts.port
        return 443 if parts.scheme == "https" else 80

    return (
        request_origin.scheme == host_origin.scheme
        and (request_origin.hostname or "").lower() == (host_origin.hostname or "").lower()
        and _port(request_origin) == _port(host_origin)
    )


@app.before_request
def _reject_cross_origin_write_requests():
    if request.method not in {"POST", "PUT", "PATCH", "DELETE"}:
        return None
    origin = (request.headers.get("Origin") or "").strip()
    if origin and not _same_origin(origin):
        return jsonify({"error": "Cross-origin write requests are not allowed."}), 403
    return None


@app.after_request
def _apply_security_headers(response):
    response.headers.setdefault("X-Content-Type-Options", "nosniff")
    response.headers.setdefault("X-Frame-Options", "DENY")
    response.headers.setdefault("Referrer-Policy", "same-origin")
    response.headers.setdefault("Permissions-Policy", "camera=(), microphone=(), geolocation=()")
    response.headers.setdefault("Cross-Origin-Opener-Policy", "same-origin")
    response.headers.setdefault("Cross-Origin-Resource-Policy", "same-origin")
    if request.path.startswith("/api/"):
        response.headers["Cache-Control"] = "no-store"
        response.headers.setdefault("Content-Security-Policy", API_CONTENT_SECURITY_POLICY)
    elif response.mimetype == "text/html":
        response.headers.setdefault("Content-Security-Policy", HTML_CONTENT_SECURITY_POLICY)
    return response


@app.errorhandler(RequestEntityTooLarge)
def _handle_request_too_large(exc):
    max_bytes = app.config.get("MAX_CONTENT_LENGTH") or DEFAULT_MAX_CONTENT_LENGTH
    description = exc.description or f"Request exceeds the maximum allowed size of {max_bytes} bytes."
    if request.path.startswith("/api/"):
        return jsonify({"error": description}), 413
    return description, 413


@app.errorhandler(UnsupportedMediaType)
def _handle_unsupported_media_type(exc):
    if request.path.startswith("/api/"):
        return jsonify({"error": exc.description or "Unsupported media type."}), 415
    return exc


@app.errorhandler(BadRequest)
def _handle_bad_request(exc):
    if request.path.startswith("/api/"):
        return jsonify({"error": exc.description or "Invalid request."}), 400
    return exc


_ALLELE_COLUMN_RE = re.compile(r"^allele(?:_?(\d+))?$")


def _normalize_allele_header(key: str) -> Optional[str]:
    match = _ALLELE_COLUMN_RE.fullmatch(key)
    if not match:
        return None
    index = match.group(1)
    return "Allele" if index is None else f"Allele_{int(index)}"


def _reference_allele_columns(df: pd.DataFrame) -> List[str]:
    cols = []
    for col in df.columns:
        label = str(col)
        if not label.startswith("Allele_"):
            continue
        suffix = label.split("_", 1)[1]
        if suffix.isdigit():
            cols.append((int(suffix), label))
    return [label for _, label in sorted(cols)]

def _build_contributor_summaries(pg_enhanced_out, mixture_ratio_value):
    contributor_ratio = None
    contributor_proportions = None
    contributor_stats = []
    contributor_genotypes = None

    if isinstance(pg_enhanced_out, dict):
        weights = pg_enhanced_out.get("weights_mean") or []
        weights_ci = pg_enhanced_out.get("weights_ci") or []
        if weights:
            positive_weights = [float(w) for w in weights if _safe_num(w) is not None and float(w) > 0]
            min_weight = min(positive_weights) if positive_weights else None
            max_weight = max(positive_weights) if positive_weights else None

            ratio_values = []
            proportion_map = {}
            for idx, weight in enumerate(weights):
                label = f"C{idx + 1}"
                mean_weight = float(weight)
                proportion_map[label] = mean_weight
                ci = weights_ci[idx] if idx < len(weights_ci) and isinstance(weights_ci[idx], dict) else {}
                ratio_to_smallest = (
                    float(mean_weight / min_weight)
                    if min_weight is not None and min_weight > 0
                    else None
                )
                ratio_to_largest = (
                    float(max_weight / mean_weight)
                    if max_weight is not None and mean_weight > 0
                    else None
                )
                ratio_values.append(ratio_to_smallest)
                contributor_stats.append(
                    {
                        "contributor": label,
                        "mean_weight": mean_weight,
                        "mean_percent": mean_weight * 100.0,
                        "q05": _safe_num(ci.get("q05")),
                        "q50": _safe_num(ci.get("q50")),
                        "q95": _safe_num(ci.get("q95")),
                        "ratio_to_smallest": ratio_to_smallest,
                        "ratio_to_largest": ratio_to_largest,
                    }
                )

            contributor_ratio = {
                "display": ":".join(f"{value:.2f}" for value in ratio_values if value is not None),
                "labels": [row["contributor"] for row in contributor_stats],
                "ratios": ratio_values,
                "basis": "pg_weight_mean_normalized_to_smallest_contributor",
            }
            contributor_proportions = proportion_map
            contributor_genotypes = pg_enhanced_out.get("contributor_genotypes")

    if contributor_ratio is None:
        try:
            ratio_float = float(mixture_ratio_value)
            if ratio_float > 0:
                contributor_ratio = {
                    "display": f"{ratio_float:.2f}:1",
                    "labels": ["Major", "Minor"],
                    "ratios": [ratio_float, 1.0],
                    "basis": "mixture_major_minor_ratio",
                }
                contributor_proportions = {
                    "Major": ratio_float / (ratio_float + 1.0),
                    "Minor": 1.0 / (ratio_float + 1.0),
                }
                contributor_stats = [
                    {
                        "contributor": "Major",
                        "mean_weight": contributor_proportions["Major"],
                        "mean_percent": contributor_proportions["Major"] * 100.0,
                        "q05": None,
                        "q50": None,
                        "q95": None,
                        "ratio_to_smallest": ratio_float,
                        "ratio_to_largest": 1.0,
                    },
                    {
                        "contributor": "Minor",
                        "mean_weight": contributor_proportions["Minor"],
                        "mean_percent": contributor_proportions["Minor"] * 100.0,
                        "q05": None,
                        "q50": None,
                        "q95": None,
                        "ratio_to_smallest": 1.0,
                        "ratio_to_largest": ratio_float,
                    },
                ]
        except Exception:
            pass

    return contributor_ratio, contributor_proportions, contributor_stats, contributor_genotypes

def _rank_alleles_for_deconvolution(df: pd.DataFrame):
    out_rows = []
    for locus, grp in df.groupby("Locus"):
        ranked = (
            grp.groupby("Allele", as_index=False)["Coverage"]
            .sum()
            .sort_values("Coverage", ascending=False)
            .reset_index(drop=True)
        )
        total_cov = float(ranked["Coverage"].sum()) if not ranked.empty else 0.0
        for rank, (_, row) in enumerate(ranked.iterrows(), start=1):
            out_rows.append({
                "Locus": locus,
                "Allele": row["Allele"],
                "Coverage": float(row["Coverage"]),
                "Rank": rank,
                "Proportion": (float(row["Coverage"]) / total_cov) if total_cov > 0 else 0.0,
            })
    return out_rows

def _build_contributor_deconvolution_rows(results, df: pd.DataFrame):
    contributor_genotypes = (
        results.get("contributor_genotypes")
        or (results.get("pg_enhanced") or {}).get("contributor_genotypes")
        or {}
    )
    if not isinstance(contributor_genotypes, dict) or not contributor_genotypes:
        return []

    locus_fit_summary = (
        (results.get("pg_enhanced") or {}).get("locus_fit_summary")
        or results.get("locus_fit_summary")
        or []
    )
    fit_lookup = {
        str(row.get("Locus")): row
        for row in locus_fit_summary
        if isinstance(row, dict) and row.get("Locus") is not None
    }

    observed = {}
    for locus, grp in df.groupby("Locus"):
        observed[str(locus)] = {
            "observed_alleles": ", ".join(sorted({str(a) for a in grp["Allele"].tolist()})),
            "total_coverage": float(pd.to_numeric(grp["Coverage"], errors="coerce").fillna(0.0).sum()),
        }

    out_rows = []
    for locus in sorted(contributor_genotypes):
        locus_rows = contributor_genotypes.get(locus) or []
        out_rows.append(
            {
                "Locus": locus,
                "contributors": [
                    {
                        "contributor": row.get("contributor"),
                        "allele1": row.get("allele1"),
                        "allele2": row.get("allele2"),
                        "posterior_prob": _safe_num(row.get("posterior_prob")),
                        "max_state_posterior": _safe_num(row.get("max_state_posterior")),
                        "allele1_support": _safe_num(row.get("allele1_support")),
                        "allele2_support": _safe_num(row.get("allele2_support")),
                        "consensus_method": row.get("consensus_method"),
                        "allele_support": row.get("allele_support") if isinstance(row.get("allele_support"), list) else [],
                    }
                    for row in locus_rows
                ],
                "observed_alleles": observed.get(str(locus), {}).get("observed_alleles"),
                "total_coverage": observed.get(str(locus), {}).get("total_coverage"),
                "expected_total_coverage": _safe_num(fit_lookup.get(str(locus), {}).get("ExpectedTotal")),
                "fit_rmse": _safe_num(fit_lookup.get(str(locus), {}).get("RMSE")),
                "mean_dropout_prob": _safe_num(fit_lookup.get(str(locus), {}).get("MeanDropoutProb")),
            }
        )
    return out_rows


def _normalize_reference_profile_df(reference_df: Optional[pd.DataFrame]) -> pd.DataFrame:
    if not isinstance(reference_df, pd.DataFrame) or reference_df.empty:
        return pd.DataFrame(columns=["Locus", "Allele"])

    ref = reference_df.copy()
    if "Locus" not in ref.columns:
        return pd.DataFrame(columns=["Locus", "Allele"])

    column_labels = pd.Index([str(col) for col in ref.columns])
    plain_allele_mask = column_labels == "Allele"
    allele_cols = _reference_allele_columns(ref)

    if plain_allele_mask.sum() > 1 and not allele_cols:
        allele_frame = ref.loc[:, plain_allele_mask].copy()
        allele_frame.columns = [f"Allele_{idx + 1}" for idx in range(allele_frame.shape[1])]
        ref = pd.concat([ref.loc[:, ~plain_allele_mask], allele_frame], axis=1)
        allele_cols = list(allele_frame.columns)

    if plain_allele_mask.sum() == 1 and not allele_cols:
        ref = ref[["Locus", "Allele"]].dropna(subset=["Allele"])
    else:
        if not allele_cols:
            allele_cols = [
                col for col in ref.columns if str(col).startswith("Allele") and str(col) != "Allele"
            ]
        if not allele_cols:
            return pd.DataFrame(columns=["Locus", "Allele"])
        ref = ref.melt(
            id_vars=["Locus"],
            value_vars=allele_cols,
            value_name="Allele",
        ).dropna(subset=["Allele"])

    ref = ref[["Locus", "Allele"]].dropna(subset=["Locus", "Allele"]).copy()
    ref["Locus"] = ref["Locus"].astype(str)
    ref["Allele"] = ref["Allele"].astype(str)
    return ref


def _lr_strength_bucket(lr_value):
    value = _safe_num(lr_value)
    if value is None or value <= 0:
        return "unavailable"
    evidence_ratio = value if value >= 1 else 1.0 / value
    if evidence_ratio >= 1e6:
        return "very strong"
    if evidence_ratio >= 1e4:
        return "strong"
    if evidence_ratio >= 1e2:
        return "moderate"
    if evidence_ratio >= 10:
        return "limited-to-moderate"
    return "limited"


def _build_reference_comparison(mixture_df, reference_df, pg_enhanced_out, has_uploaded_reference):
    reference_long = _normalize_reference_profile_df(reference_df)
    if reference_long.empty:
        return {
            "available": False,
            "source": "none",
            "source_label": "No reference profile available",
            "independent_reference": False,
            "summary": {
                "reference_loci": 0,
                "mixture_loci": int(mixture_df["Locus"].nunique()) if "Locus" in mixture_df.columns else 0,
                "compared_loci": 0,
                "fully_represented_loci": 0,
                "partially_represented_loci": 0,
                "not_represented_loci": 0,
                "not_observed_loci": 0,
                "mean_match_ratio_compared": None,
                "reference_alleles_total": 0,
                "reference_alleles_observed": 0,
                "posterior_inclusion_mean": None,
            },
            "rows": [],
            "notes": ["No reference profile was available for comparison to the mixture."],
        }

    usable_mix = apply_summary_qc_filter(mixture_df.copy())
    if usable_mix.empty:
        usable_mix = mixture_df.copy()
    usable_mix = usable_mix.copy()
    usable_mix["Locus"] = usable_mix["Locus"].astype(str)
    usable_mix["Allele"] = usable_mix["Allele"].astype(str)
    if "Coverage" in usable_mix.columns:
        usable_mix["Coverage"] = pd.to_numeric(usable_mix["Coverage"], errors="coerce").fillna(0.0)

    reference_map = {
        str(locus): sorted({str(allele) for allele in grp["Allele"].tolist()})
        for locus, grp in reference_long.groupby("Locus")
    }
    mixture_map = {
        str(locus): sorted({str(allele) for allele in grp["Allele"].tolist()})
        for locus, grp in usable_mix.groupby("Locus")
    }
    mixture_cov = {
        str(locus): float(pd.to_numeric(grp["Coverage"], errors="coerce").fillna(0.0).sum())
        for locus, grp in usable_mix.groupby("Locus")
    } if "Coverage" in usable_mix.columns else {}

    posterior_inclusion = {}
    if isinstance(pg_enhanced_out, dict):
        raw_inclusion = pg_enhanced_out.get("posterior_inclusion") or {}
        if isinstance(raw_inclusion, dict):
            posterior_inclusion = {str(k): _safe_num(v) for k, v in raw_inclusion.items()}

    locus_lr_lookup = {}
    if isinstance(pg_enhanced_out, dict):
        raw_locus_rows = pg_enhanced_out.get("pg_lr_locus_rows") or []
        for row in raw_locus_rows:
            if isinstance(row, dict) and row.get("Locus") is not None:
                locus_lr_lookup[str(row.get("Locus"))] = row

    rows = []
    status_order = {
        "fully_represented": 0,
        "partially_represented": 1,
        "not_represented": 2,
        "not_observed_in_mixture": 3,
    }
    for locus in sorted(reference_map):
        reference_alleles = reference_map.get(locus, [])
        mixture_alleles = mixture_map.get(locus, [])
        shared_alleles = sorted(set(reference_alleles) & set(mixture_alleles))
        ref_count = len(reference_alleles)
        match_ratio = (len(shared_alleles) / ref_count) if ref_count > 0 else None

        if not mixture_alleles:
            status = "not_observed_in_mixture"
        elif match_ratio is not None and match_ratio >= 0.999999:
            status = "fully_represented"
        elif match_ratio is not None and match_ratio > 0.0:
            status = "partially_represented"
        else:
            status = "not_represented"

        locus_lr = locus_lr_lookup.get(locus, {})
        contributor_posteriors = locus_lr.get("matched_contributor_posteriors") or []
        best_contributor = None
        best_contributor_posterior = None
        if isinstance(contributor_posteriors, list) and contributor_posteriors:
            best = max(
                contributor_posteriors,
                key=lambda item: _safe_num((item or {}).get("posterior_prob")) or float("-inf"),
            )
            if isinstance(best, dict):
                best_contributor = best.get("contributor")
                best_contributor_posterior = _safe_num(best.get("posterior_prob"))

        rows.append(
            {
                "Locus": locus,
                "ReferenceAlleles": reference_alleles,
                "MixtureAlleles": mixture_alleles,
                "SharedAlleles": shared_alleles,
                "MatchRatio": _safe_num(match_ratio),
                "Status": status,
                "Compared": bool(mixture_alleles),
                "TotalMixtureCoverage": _safe_num(mixture_cov.get(locus)),
                "PosteriorInclusion": _safe_num(posterior_inclusion.get(locus)),
                "LocusLR": _safe_num(locus_lr.get("lr")),
                "LocusLog10LR": _safe_num(locus_lr.get("log10_lr")),
                "BestContributor": best_contributor,
                "BestContributorPosterior": best_contributor_posterior,
            }
        )

    rows.sort(key=lambda row: (status_order.get(row.get("Status"), 99), str(row.get("Locus"))))

    compared_rows = [row for row in rows if row.get("Compared")]
    full_rows = [row for row in compared_rows if row.get("Status") == "fully_represented"]
    partial_rows = [row for row in compared_rows if row.get("Status") == "partially_represented"]
    absent_rows = [row for row in compared_rows if row.get("Status") == "not_represented"]
    not_observed_rows = [row for row in rows if row.get("Status") == "not_observed_in_mixture"]

    match_values = [_safe_num(row.get("MatchRatio")) for row in compared_rows]
    usable_match_values = [value for value in match_values if value is not None]
    posterior_values = [_safe_num(row.get("PosteriorInclusion")) for row in compared_rows]
    usable_posterior_values = [value for value in posterior_values if value is not None]

    summary = {
        "reference_loci": len(reference_map),
        "mixture_loci": int(usable_mix["Locus"].nunique()) if "Locus" in usable_mix.columns else 0,
        "compared_loci": len(compared_rows),
        "fully_represented_loci": len(full_rows),
        "partially_represented_loci": len(partial_rows),
        "not_represented_loci": len(absent_rows),
        "not_observed_loci": len(not_observed_rows),
        "mean_match_ratio_compared": (
            float(sum(usable_match_values) / len(usable_match_values))
            if usable_match_values else None
        ),
        "reference_alleles_total": int(sum(len(row.get("ReferenceAlleles") or []) for row in rows)),
        "reference_alleles_observed": int(sum(len(row.get("SharedAlleles") or []) for row in rows)),
        "posterior_inclusion_mean": (
            float(sum(usable_posterior_values) / len(usable_posterior_values))
            if usable_posterior_values else None
        ),
    }

    notes = []
    if has_uploaded_reference:
        notes.append("Comparison is based on the uploaded external reference profile.")
    else:
        notes.append("No uploaded external reference file was supplied for direct comparison.")
    if summary["not_observed_loci"] > 0:
        notes.append(
            f"{summary['not_observed_loci']} reference loci were not present in the mixture file and were not evaluated."
        )

    return {
        "available": True,
        "source": "uploaded_reference" if has_uploaded_reference else "reference_profile",
        "source_label": "Uploaded reference profile" if has_uploaded_reference else "Reference profile",
        "independent_reference": bool(has_uploaded_reference),
        "summary": summary,
        "rows": rows,
        "notes": notes,
    }


def _build_case_conclusion(
    reference_comparison,
    lr_value,
    lr_method,
    lr_is_reference_specific: bool = True,
    lr_proxy_value=None,
):
    available = bool((reference_comparison or {}).get("available"))
    source_label = (reference_comparison or {}).get("source_label") or "Reference profile"
    summary = (reference_comparison or {}).get("summary") or {}
    compared_loci = int(summary.get("compared_loci") or 0)
    full_loci = int(summary.get("fully_represented_loci") or 0)
    partial_loci = int(summary.get("partially_represented_loci") or 0)
    absent_loci = int(summary.get("not_represented_loci") or 0)
    not_observed_loci = int(summary.get("not_observed_loci") or 0)
    mean_match_ratio = _safe_num(summary.get("mean_match_ratio_compared"))
    mean_posterior_inclusion = _safe_num(summary.get("posterior_inclusion_mean"))
    lr_num = _safe_num(lr_value)
    lr_method_text = str(lr_method or "Likelihood ratio")

    if not available:
        return {
            "title": "Case Conclusion",
            "direction": "unavailable",
            "overall": "No reference profile was available for direct comparison to the mixture.",
            "points": [
                "A reference-to-mixture conclusion cannot be drawn until a reference file is supplied."
            ],
        }

    points = []
    if compared_loci > 0:
        points.append(
            f"{source_label} overlapped the mixture at {compared_loci} loci, with "
            f"{full_loci} full allele-overlap loci, {partial_loci} partial-overlap loci, and "
            f"{absent_loci} loci not represented in the observed mixture alleles."
        )
        if mean_match_ratio is not None:
            points.append(
                f"Mean allele-overlap ratio across the compared loci was {mean_match_ratio * 100.0:.1f}%."
            )
    else:
        points.append("No reference loci were directly comparable to the loci observed in the mixture file.")

    if not_observed_loci > 0:
        points.append(
            f"{not_observed_loci} reference loci were absent from the uploaded mixture file and were therefore not evaluated."
        )

    if mean_posterior_inclusion is not None:
        points.append(
            f"Mean posterior inclusion probability across the compared loci was {mean_posterior_inclusion * 100.0:.1f}%."
        )

    independent_reference = bool((reference_comparison or {}).get("independent_reference"))
    if not independent_reference:
        points.append(
            "This comparison is descriptive only because the reference profile was derived from the mixture rather than uploaded independently."
        )
        return {
            "title": "Case Conclusion",
            "direction": "non_independent_reference",
            "overall": (
                "No independent reference-to-mixture conclusion can be made because an uploaded external "
                "reference file was not provided."
            ),
            "points": points,
        }

    if not lr_is_reference_specific:
        proxy_num = _safe_num(lr_proxy_value)
        if proxy_num is not None:
            points.append(
                f"A deterministic mixture-only LR proxy of {proxy_num:.3g} was calculated for evidence-scale context, "
                "but it was not used as support for including or excluding the uploaded reference."
            )
        return {
            "title": "Case Conclusion",
            "direction": "descriptive_only",
            "overall": (
                "The uploaded reference can be compared descriptively to the mixture, but no quantitative "
                "reference-specific likelihood ratio was available under the current model settings."
            ),
            "points": points,
        }

    if lr_num is None:
        overall = (
            "The uploaded reference can be compared descriptively to the mixture, but no quantitative "
            "reference-specific likelihood ratio was available."
        )
        direction = "descriptive_only"
    elif lr_num > 1.0:
        strength = _lr_strength_bucket(lr_num)
        overall = (
            f"The uploaded reference is more consistent with inclusion in the mixture than exclusion under "
            f"the current model settings ({strength} support; LR = {lr_num:.3g}; method: {lr_method_text})."
        )
        direction = "inclusion_supported"
    elif 0.0 < lr_num < 1.0:
        strength = _lr_strength_bucket(lr_num)
        overall = (
            f"The uploaded reference is less consistent with inclusion in the mixture than exclusion under "
            f"the current model settings ({strength} support for exclusion; LR = {lr_num:.3g}; method: {lr_method_text})."
        )
        direction = "exclusion_supported"
    else:
        overall = (
            f"The likelihood ratio was neutral or non-informative under the current model settings "
            f"(method: {lr_method_text})."
        )
        direction = "neutral"

    return {
        "title": "Case Conclusion",
        "direction": direction,
        "overall": overall,
        "points": points,
    }

def _require_columns(df: pd.DataFrame, needed: List[str], name="Data"):
    missing = [c for c in needed if c not in df.columns]
    if missing:
        raise ValueError(f"{name} missing columns: {', '.join(missing)}")

###############################################################################
# JSON SAFE CONVERSION
###############################################################################

def make_json_safe(obj):
    """
    Recursively convert pandas / numpy objects into JSON-serializable types.
    """

    if isinstance(obj, pd.DataFrame):
        return obj.to_dict(orient="records")

    if isinstance(obj, pd.Series):
        return obj.to_dict()

    if isinstance(obj, dict):
        return {k: make_json_safe(v) for k, v in obj.items()}

    if isinstance(obj, list):
        return [make_json_safe(v) for v in obj]

    if isinstance(obj, (np.integer, np.floating)):
        value = float(obj)
        return value if math.isfinite(value) else None

    if isinstance(obj, float):
        return obj if math.isfinite(obj) else None

    if isinstance(obj, (np.bool_)):
        return bool(obj)

    if pd.isna(obj):
        return None

    return obj       



###############################################################################
# 2. FILE PARSING HELPERS
###############################################################################

# Required columns for mixture and reference tables
_MIX_REQUIRED = ["#Type", "Locus", "Allele", "QC Flag", "Proportion", "Coverage"]
_REF_REQUIRED = ["#Type", "Locus", "QC Flag"]

def _normalize_columns(df: pd.DataFrame) -> pd.DataFrame:
    """Normalize column headers to expected format."""
    mapping = {}
    for col in df.columns:
        k = _stdkey(col)
        if k in ("type", "#type"):
            mapping[col] = "#Type"
        elif k == "locus":
            mapping[col] = "Locus"
        else:
            allele_header = _normalize_allele_header(k)
            if allele_header:
                mapping[col] = allele_header
                continue
        if col in mapping:
            continue
        if k in ("qc_flag", "qc", "flag"):
            mapping[col] = "QC Flag"
        elif k.startswith("proportion"):
            mapping[col] = "Proportion"
        elif k in ("coverage", "height", "readcount", "reads"):
            mapping[col] = "Coverage"

    if mapping:
        df = df.rename(columns=mapping)
    return df

def _read_table(file_storage):
    """Read CSV or Excel according to uploaded file."""
    filename = _validate_upload_file(
        file_storage,
        label="Table",
        allowed_extensions=ALLOWED_TABLE_EXTENSIONS,
    ).lower()
    try:
        file_storage.stream.seek(0)
    except Exception:
        pass
    if filename.endswith(".csv"):
        df = pd.read_csv(file_storage)
    elif filename.endswith(".xlsx"):
        df = pd.read_excel(file_storage, sheet_name=0, engine="openpyxl")
    else:
        raise ValueError("Only .csv or .xlsx supported.")
    return df

def _parse_mixture_file(file_storage):
    """Parse user's mixture file using new-style headers."""
    _validate_upload_file(file_storage, label="Mixture", allowed_extensions=ALLOWED_TABLE_EXTENSIONS)
    df = _read_table(file_storage)
    df = _normalize_columns(df)
    _require_columns(df, _MIX_REQUIRED, "Mixture")
    df["Proportion"] = df["Proportion"].apply(_parse_percent_value)
    df["Coverage"] = pd.to_numeric(df["Coverage"], errors="coerce").fillna(0)
    df["Allele"] = df["Allele"].astype(str)
    return df

def _parse_reference_file(file_storage):
    """Parse provided suspect reference file."""
    _validate_upload_file(file_storage, label="Reference", allowed_extensions=ALLOWED_TABLE_EXTENSIONS)
    df = _read_table(file_storage)
    df = _normalize_columns(df)
    _require_columns(df, _REF_REQUIRED, "Reference")
    if "Allele" in df.columns:
        df["Allele"] = df["Allele"].astype(str)
        return df

    allele_cols = _reference_allele_columns(df)
    if not allele_cols:
        raise ValueError(
            "Reference missing allele columns: expected 'Allele' or numbered columns such as "
            "'Allele_1' and 'Allele_2'"
        )
    return df

###############################################################################
# 3. FREQUENCY-BASED FILTERING & SUSPECT SELECTION
###############################################################################

def _validate_uploaded_frequency_file(
    mix_df: pd.DataFrame,
    suspect_df: Optional[pd.DataFrame],
    allele_freqs: Optional[dict],
):
    required_sources = [("mixture", mix_df)]
    reference_long = _normalize_reference_profile_df(suspect_df)
    if not reference_long.empty:
        required_sources.append(("reference", reference_long))
    coverage = assess_frequency_coverage(
        allele_freqs,
        required_sources,
        context="server analysis",
        allow_partial=True,
    )
    return {
        "coverage": coverage,
        "mixture_df": filter_profile_to_supported_loci(mix_df, coverage.supported_loci),
        "reference_df": filter_profile_to_supported_loci(suspect_df, coverage.supported_loci),
        "warnings": build_frequency_coverage_warnings(coverage),
    }


def _extend_unique_warnings(target: list[str], extra: list[str]):
    for warning in extra:
        if warning and warning not in target:
            target.append(warning)


def _pg_convergence_warnings(convergence) -> list[str]:
    """
    Build reviewer-facing warnings from the enhanced-PG convergence block.

    Returns an empty list when PG did not run, when only one chain was requested
    (no R-hat is computable), or when the fit met the convergence criterion.
    """
    if not isinstance(convergence, dict):
        return []
    if convergence.get("converged") is not False:
        return []

    def _fmt(value, spec: str) -> str:
        return format(value, spec) if isinstance(value, (int, float)) else "n/a"

    detail = [
        f"max split-R-hat {_fmt(convergence.get('max_rhat'), '.3f')} "
        f"(threshold {_fmt(convergence.get('rhat_threshold'), '.2f')})",
        f"min ESS {_fmt(convergence.get('min_ess'), '.0f')} "
        f"(threshold {_fmt(convergence.get('ess_threshold'), '.0f')})",
    ]
    warnings = [
        "Enhanced PG MCMC did not meet the convergence criterion ("
        + "; ".join(detail)
        + "). Posterior summaries and any PG-derived likelihood ratio are provisional "
          "and should not be reported without rerunning with more iterations or chains."
    ]

    lagging = sorted(
        (
            (name, stats)
            for name, stats in (convergence.get("parameters") or {}).items()
            if isinstance(stats, dict)
            and isinstance(stats.get("ess"), (int, float))
            and stats["ess"] < (convergence.get("ess_threshold") or 400.0)
        ),
        key=lambda item: item[1]["ess"],
    )[:4]
    if lagging:
        warnings.append(
            "Worst-mixing PG parameters: "
            + ", ".join(
                f"{name} (ESS {_fmt(stats.get('ess'), '.0f')}, "
                f"R-hat {_fmt(stats.get('rhat'), '.3f')})"
                for name, stats in lagging
            )
            + "."
        )
    return warnings

def send_progress(
    pct: int,
    message: str = "",
    step: Optional[str] = None,
    detail: Optional[str] = None,
    status: str = "in_progress",
):
    payload = {
        "progress": max(0, min(100, int(pct))),
        "message": message,
        "step": step,
        "detail": detail,
        "status": status,
    }
    meta = PROGRESS_STEP_METADATA.get(step or "")
    if meta:
        payload["step_title"] = meta["title"]
        payload["step_description"] = meta["description"]

    # Scope progress to the requesting client when it sends its socket id, so
    # concurrent analyses in different tabs/users do not see interleaved
    # updates. Fall back to a broadcast only when no sid is available.
    room = None
    try:
        room = (request.form.get("sid") or "").strip() or None
    except Exception:
        room = None
    if room:
        socketio.emit("progress", payload, to=room)
    else:
        socketio.emit("progress", payload)
    socketio.sleep(0)

###############################################################################
# 4. PROBABILISTIC GENOTYPING HELPERS
###############################################################################

def _load_bp_table(json_text: Optional[str]):
    """Parse locus→allele→bp mapping from JSON."""
    if not json_text:
        return None
    if len(json_text) > MAX_BP_TABLE_JSON_CHARS:
        raise ValueError("Fragment length JSON exceeds the maximum allowed size.")
    try:
        tbl = json.loads(json_text)
    except json.JSONDecodeError as exc:
        raise ValueError(f"Fragment length JSON is invalid: {exc.msg}") from exc
    except Exception as exc:
        raise ValueError(f"Fragment length JSON could not be parsed: {exc}") from exc
    if not isinstance(tbl, dict):
        raise ValueError("Fragment length JSON must be an object mapping loci to allele bp values.")
    return tbl

def _parse_json_list(text):
    """Parse JSON list safely; return None if invalid."""
    if not text:
        return None
    try:
        obj = json.loads(text)
        return obj if isinstance(obj, list) else None
    except Exception:
        return None


def _parse_frequency_file(file_storage):
    """Parse the uploaded allele-frequency JSON file."""
    _validate_upload_file(
        file_storage,
        label="Allele frequency",
        allowed_extensions=ALLOWED_FREQUENCY_EXTENSIONS,
    )
    try:
        file_storage.stream.seek(0)
    except Exception:
        pass
    try:
        payload = json.load(file_storage)
    except json.JSONDecodeError as exc:
        raise ValueError(f"Could not parse frequency JSON: {exc.msg}") from exc
    except Exception as exc:
        raise ValueError(f"Could not parse frequency JSON: {exc}") from exc
    if not isinstance(payload, dict):
        raise ValueError("Frequency JSON must be an object mapping loci to allele frequencies.")
    return payload

###############################################################################
# 5. MAIN ANALYSIS ROUTE
###############################################################################

@app.route("/api/analyze", methods=["POST"])
def analyze():
    """
    Core analysis route:
    - Parse mixture
    - Parse suspect (optional)
    - Load allele frequencies (required)
    - Compute mixture properties, RMP, CPI, LR
    - Run PG engines (legacy, enhanced, grid)
    - Return full JSON response
    """

    warnings_list = []
    allele_freqs = None
    analysis_mixture_df = None
    analysis_suspect_df = None
    frequency_support = None
    send_progress(
        5,
        "Initializing analysis...",
        step="initialize",
        detail="Preparing uploaded files, validating request structure, and allocating progress tracking.",
    )

    try:
        # ----------------------------------------------------------------------
        # Parse mixture
        # ----------------------------------------------------------------------
        mixture_file = request.files.get("mixture")
        if not mixture_file or not mixture_file.filename:
            return jsonify({"error": "No mixture file uploaded"}), 400
        mixture_filename = _safe_upload_filename(mixture_file, "mixture.csv")
        send_progress(
            10,
            "Starting analysis…",
            step="mixture_input",
            detail="Reading the uploaded mixture table and standardizing required columns.",
        )
        mixture_df = _parse_mixture_file(mixture_file)

        # ----------------------------------------------------------------------
        # Parse suspect reference (optional)
        # ----------------------------------------------------------------------
        suspect_df = None
        suspect_file = request.files.get("suspect")
        has_uploaded_suspect = bool(suspect_file and suspect_file.filename)
        reference_filename = _safe_upload_filename(suspect_file, "reference.csv") if has_uploaded_suspect else None
        if has_uploaded_suspect:
            try:
                suspect_df = _parse_reference_file(suspect_file)
            except Exception as e:
                return jsonify({"error": f"Could not parse reference file: {e}"}), 400
        send_progress(
            20,
            "Reference input processed",
            step="reference_input",
            detail=(
                "Uploaded reference profile parsed successfully and queued for direct comparison."
                if has_uploaded_suspect
                else "No reference profile was uploaded; direct reference-to-mixture comparison will remain unavailable."
            ),
            status="completed",
        )
        # ----------------------------------------------------------------------
        # Load allele frequencies (required)
        # ----------------------------------------------------------------------
        freq_file = request.files.get("freqs")
        if not freq_file or not freq_file.filename:
            return jsonify({
                "error": "No allele frequency file uploaded. Upload a frequency JSON file to run analysis."
            }), 400
        try:
            frequency_filename = _safe_upload_filename(freq_file, "frequencies.json")
            allele_freqs = _parse_frequency_file(freq_file)
        except Exception as e:
            return jsonify({"error": f"Could not parse frequency JSON: {e}"}), 400
        send_progress(
            30,
            "Allele frequencies loaded",
            step="frequency_input",
            detail="Uploaded allele frequency JSON was parsed and normalized for downstream calculations.",
            status="completed",
        )

        # ----------------------------------------------------------------------
        # Validate frequency coverage against uploaded evidence
        # ----------------------------------------------------------------------
        frequency_support = _validate_uploaded_frequency_file(
            mixture_df,
            suspect_df,
            allele_freqs,
        )
        allele_freqs = frequency_support["coverage"].covered_freqs
        analysis_mixture_df = frequency_support["mixture_df"]
        analysis_suspect_df = frequency_support["reference_df"]
        _extend_unique_warnings(warnings_list, frequency_support["warnings"])
        supported_locus_count = len(frequency_support["coverage"].supported_loci)
        excluded_locus_count = len(frequency_support["coverage"].excluded_loci)
        send_progress(
            40,
            "Frequency coverage validated",
            step="frequency_validation",
            detail=(
                f"Validated complete frequency support for {supported_locus_count} loci."
                + (
                    f" {excluded_locus_count} loci will be skipped in frequency-backed calculations because the uploaded frequency data was incomplete."
                    if excluded_locus_count > 0
                    else ""
                )
            ),
            status="completed",
        )

        # ----------------------------------------------------------------------
        # Parameters
        # ----------------------------------------------------------------------
        try:
            theta = float(request.form.get("theta", 0.01))
        except:
            theta = 0.01
        if not math.isfinite(theta) or theta < 0.0 or theta > 1.0:
            theta = 0.01

        hd_def = (request.form.get("kinship_hd", "unrelated") or "unrelated").lower()
        hyp = Hypotheses(
            prosecution="unrelated",
            defense=hd_def if hd_def in ("unrelated", "sibling", "parent_child") else "unrelated"
        )

        uaf_db_size = request.form.get("uaf_db_size")
        uaf_db_size = int(uaf_db_size) if str(uaf_db_size).isdigit() else None
        if uaf_db_size is not None and uaf_db_size <= 0:
            uaf_db_size = None

        # ----------------------------------------------------------------------
        # Initialize analyzer
        # ----------------------------------------------------------------------
        analyzer = DNAMixtureAnalyzer(analysis_mixture_df)
        analyzer.detect_mixture()
        analyzer.estimate_contributor_ratio()
        send_progress(
            50,
            "Basic mixture analysis complete",
            step="basic_analysis",
            detail=(
                f"Mixture loci were assessed across {int(analysis_mixture_df['Locus'].nunique())} frequency-supported loci "
                "and the contributor ratio estimate was generated."
            ),
            status="completed",
        )

        # Suspect comparison
        suspect_used_recs = []
        if isinstance(analysis_suspect_df, pd.DataFrame) and not analysis_suspect_df.empty:
            try:
                analyzer.compare_to_suspect(analysis_suspect_df)
                suspect_used_recs = analysis_suspect_df.to_dict(orient="records")
            except Exception as e:
                warnings_list.append(f"Suspect comparison error: {e}")

        send_progress(
            55,
            "Computing population statistics…",
            step="population_statistics",
            detail="Calculating deterministic RMP, CPI, LR proxy, and comparison support values.",
        )

        # ----------------------------------------------------------------------
        # Compute RMP / CPI / LR
        # ----------------------------------------------------------------------
        analyzer.compute_probabilities(
            allele_freqs=allele_freqs,
            theta=theta,
            hyp=hyp,
            uaf_db_size=uaf_db_size,
        )
        send_progress(
            65,
            "Population statistics complete",
            step="population_statistics",
            detail="Deterministic likelihood calculations finished successfully.",
            status="completed",
        )
        # ----------------------------------------------------------------------
        # NEW: Enhanced PG controls
        # ----------------------------------------------------------------------
        run_pg_enhanced_flag = request.form.get("run_pg_enhanced", "false") == "true"
        run_grid_pg_flag     = request.form.get("run_grid_pg", "false") == "true"

        frag_mode = str(request.form.get("frag_mode", "repeat10") or "repeat10").strip().lower()
        if frag_mode not in ALLOWED_FRAGMENT_MODES:
            raise ValueError(
                f"Unsupported fragment mode '{frag_mode}'. Allowed values: {', '.join(sorted(ALLOWED_FRAGMENT_MODES))}."
            )
        bp_table_json = request.form.get("bp_table_json")
        bp_table = _load_bp_table(bp_table_json)
        if frag_mode == "custom" and not bp_table:
            raise ValueError("Custom fragment mode requires a valid fragment length JSON mapping.")

        pg_enh_k_choice = str(request.form.get("pg_enh_K", "2") or "2").strip().lower()
        if pg_enh_k_choice == "auto":
            pg_enh_k = "auto"
        else:
            pg_enh_k = _safe_int(pg_enh_k_choice, 2)
            if pg_enh_k not in (1, 2, 3, 4, 5, 6):
                pg_enh_k = 2
                pg_enh_k_choice = "2"
        # Defaults are sized so a default run actually clears the split-R-hat gate.
        # At 3000/1000 the sampler reported min ESS in the single digits, so every
        # analysis came back flagged as non-converged.
        pg_enh_iters = max(50, min(_safe_int(request.form.get("pg_enh_iters", 30000), 30000), 200000))
        pg_enh_burn = max(0, min(_safe_int(request.form.get("pg_enh_burn", 10000), 10000), max(pg_enh_iters - 1, 0)))
        pg_enh_thin = max(1, min(_safe_int(request.form.get("pg_enh_thin", 5), 5), 1000))
        pg_enh_seed = max(0, min(_safe_int(request.form.get("pg_enh_seed", 1337), 1337), 2**32 - 1))
        pg_enh_chains = max(1, min(_safe_int(request.form.get("pg_enh_chains", 4), 4), 8))

        default_grid_rho = [0.0, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30]
        default_grid_d = [0.0, 0.05, 0.10, 0.20, 0.30, 0.40]
        default_grid_rin = [0.00, 0.02, 0.04, 0.06, 0.08, 0.10]
        default_grid_delta = [0.000, 0.005, 0.010, 0.015, 0.020]
        grid_rho = grid_d = grid_rin = grid_delta = None
        grid_kappa = 15.0

        # ----------------------------------------------------------------------
        # Enhanced PG (additive, does NOT replace legacy PG)
        # ----------------------------------------------------------------------
        if run_pg_enhanced_flag:
            send_progress(
                75,
                "Running Enhanced PG (MCMC)...",
                step="enhanced_pg",
                detail=(
                    "Launching the enhanced PG engine with "
                    + (
                        "automatic contributor-model selection across an evidence-informed K range."
                        if pg_enh_k_choice == "auto"
                        else f"fixed contributor model K={pg_enh_k}."
                    )
                ),
            )
            try:
                analyzer.run_pg_enhanced(
                    allele_freqs=allele_freqs,
                    theta=theta,
                    K=pg_enh_k,
                    iters=pg_enh_iters,
                    burn=pg_enh_burn,
                    thin=pg_enh_thin,
                    frag_mode=frag_mode,
                    bp_table=bp_table,
                    seed=pg_enh_seed,
                    suspect_profile=analysis_suspect_df,
                    auto_k_choices=None,
                    chains=pg_enh_chains,
                )
                send_progress(
                    85,
                    "Enhanced PG complete",
                    step="enhanced_pg",
                    detail="Enhanced PG posterior summaries, contributor weights, and locus statistics were produced.",
                    status="completed",
                )
            except Exception as e:
                analyzer.results["pg_enhanced_error"] = str(e)
                send_progress(
                    85,
                    "Enhanced PG failed",
                    step="enhanced_pg",
                    detail=str(e),
                    status="error",
                )
        else:
            send_progress(
                75,
                "Enhanced PG skipped",
                step="enhanced_pg",
                detail="Enhanced PG was not requested for this run.",
                status="skipped",
            )

        # ----------------------------------------------------------------------
        # Grid PG
        # ----------------------------------------------------------------------
        if run_grid_pg_flag:
            send_progress(
                90,
                "Running Grid PG...",
                step="grid_pg",
                detail="Evaluating the configured grid across dropout, stutter, drop-in, and degradation values.",
            )
            raw_grid_rho = request.form.get("grid_rho")
            raw_grid_d = request.form.get("grid_d")
            raw_grid_rin = request.form.get("grid_rin")
            raw_grid_delta = request.form.get("grid_delta")
            parsed_grid_rho = _parse_json_list(raw_grid_rho)
            parsed_grid_d = _parse_json_list(raw_grid_d)
            parsed_grid_rin = _parse_json_list(raw_grid_rin)
            parsed_grid_delta = _parse_json_list(raw_grid_delta)
            if raw_grid_rho and parsed_grid_rho is None:
                raise ValueError("rho grid must be valid JSON.")
            if raw_grid_d and parsed_grid_d is None:
                raise ValueError("dropout grid must be valid JSON.")
            if raw_grid_rin and parsed_grid_rin is None:
                raise ValueError("drop-in grid must be valid JSON.")
            if raw_grid_delta and parsed_grid_delta is None:
                raise ValueError("degradation grid must be valid JSON.")

            grid_rho = _normalize_numeric_grid(
                    parsed_grid_rho,
                    label="rho",
                    min_value=0.0,
                    max_value=1.0,
                )
            grid_d = _normalize_numeric_grid(
                    parsed_grid_d,
                    label="dropout",
                    min_value=0.0,
                    max_value=1.0,
                )
            grid_rin = _normalize_numeric_grid(
                    parsed_grid_rin,
                    label="drop-in",
                    min_value=0.0,
                    max_value=1.0,
                )
            grid_delta = _normalize_numeric_grid(
                    parsed_grid_delta,
                    label="degradation",
                    min_value=0.0,
                    max_value=1.0,
                )
            _ensure_grid_budget(
                grid_rho or default_grid_rho,
                grid_d or default_grid_d,
                grid_rin or default_grid_rin,
                grid_delta or default_grid_delta,
            )

            try:
                analyzer.run_grid_pg(
                    allele_freqs=allele_freqs,
                    frag_mode=frag_mode,
                    bp_table=bp_table,
                    grid_rho=grid_rho,
                    grid_d=grid_d,
                    grid_rin=grid_rin,
                    grid_delta=grid_delta,
                )
                send_progress(
                    95,
                    "Grid PG complete",
                    step="grid_pg",
                    detail="Grid PG completed and the highest-posterior states were summarized by locus.",
                    status="completed",
                )   
            except Exception as e:
                analyzer.results["grid_pg_error"] = str(e)
                send_progress(
                    95,
                    "Grid PG failed",
                    step="grid_pg",
                    detail=str(e),
                    status="error",
                )
        else:
            send_progress(
                90,
                "Grid PG skipped",
                step="grid_pg",
                detail="Grid PG was not requested for this run.",
                status="skipped",
            )

        resolved_grid_rho = grid_rho if isinstance(grid_rho, list) and grid_rho else default_grid_rho
        resolved_grid_d = grid_d if isinstance(grid_d, list) and grid_d else default_grid_d
        resolved_grid_rin = grid_rin if isinstance(grid_rin, list) and grid_rin else default_grid_rin
        resolved_grid_delta = grid_delta if isinstance(grid_delta, list) and grid_delta else default_grid_delta

        # ----------------------------------------------------------------------
        # Advanced descriptive interpretation (NOC, Mx, degradation, complexity)
        # ----------------------------------------------------------------------
        send_progress(
            96,
            "Computing advanced interpretation…",
            step="finalize",
            detail="Estimating contributor count, mixture proportion, degradation, and complexity metrics.",
        )
        try:
            advanced_interpretation = analyzer.compute_advanced_interpretation(
                allele_freqs=allele_freqs,
                bp_table=bp_table,
            )
        except Exception as exc:
            advanced_interpretation = {"available": False, "reason": f"Advanced interpretation failed: {exc}"}
            analyzer.results["advanced_interpretation"] = advanced_interpretation

        # ----------------------------------------------------------------------
        # Final results dictionary - FIXED STRUCTURE FOR FRONTEND
        # ----------------------------------------------------------------------
        out = analyzer.export_results()
        
        # Ensure out is a dictionary
        if not isinstance(out, dict):
            out = {}

        # Get basic values from the validated analysis output
        pg_enhanced_out = out.get("pg_enhanced") if isinstance(out.get("pg_enhanced"), dict) else {}
        selected_pg_k = None
        try:
            selected_pg_k = int(pg_enhanced_out.get("K"))
        except Exception:
            selected_pg_k = None

        contributors = out.get("contributors")
        if contributors is None:
            contributors = selected_pg_k if selected_pg_k is not None else getattr(analyzer, 'n_contributors', 2)
        basic_lr_value = out.get(
            "lr_proxy",
            out.get(
                "LR_proxy",
                out.get(
                    "LR_mixture_proxy",
                    out.get("lr", out.get("LR", out.get("likelihood_ratio"))),
                ),
            ),
        )
        pg_lr_value = pg_enhanced_out.get("pg_lr")
        lr_reference_specific = (
            has_uploaded_suspect
            and _safe_num(pg_lr_value) is not None
            and float(pg_lr_value) > 0
        )
        if lr_reference_specific:
            lr_value = float(pg_lr_value)
            lr_method = "Enhanced PG suspect-inclusion LR"
        elif has_uploaded_suspect:
            lr_value = None
            lr_method = (
                "No reference-specific LR available; deterministic mixture-only proxy is reported separately"
            )
        else:
            lr_value = basic_lr_value
            lr_method = "Deterministic mixture-only proxy LR (1/RMP)"
        rmp_value = out.get("rmp", out.get("RMP", out.get("random_match_probability")))
        cpi_value = out.get("cpi", out.get("CPI"))
        ratio_value = out.get("ratio")
        num_loci = len(analysis_mixture_df["Locus"].unique()) if isinstance(analysis_mixture_df, pd.DataFrame) and "Locus" in analysis_mixture_df.columns else 0
        input_num_loci = len(mixture_df["Locus"].unique()) if "Locus" in mixture_df.columns else 0

        contributor_ratio, contributor_proportions, contributor_stats, contributor_genotypes = (
            _build_contributor_summaries(pg_enhanced_out, ratio_value)
        )
        reference_comparison = _build_reference_comparison(
            mixture_df=mixture_df,
            reference_df=suspect_df,
            pg_enhanced_out=pg_enhanced_out,
            has_uploaded_reference=has_uploaded_suspect,
        )
        case_conclusion = _build_case_conclusion(
            reference_comparison=reference_comparison,
            lr_value=lr_value,
            lr_method=lr_method,
            lr_is_reference_specific=lr_reference_specific,
            lr_proxy_value=basic_lr_value,
        )

        # Surface MCMC non-convergence in the top-level warnings so it travels with
        # the result into the report and any export, not only the diagnostics panel.
        # An LR read off a non-converged chain is not a reportable figure.
        _extend_unique_warnings(
            warnings_list, _pg_convergence_warnings(pg_enhanced_out.get("convergence"))
        )

        # Create properly structured results for frontend
        formatted_results = {
            # Top-level values the frontend expects
            "contributors": contributors,
            "lr": lr_value,
            "likelihood_ratio": lr_value,
            "lr_method": lr_method,
            "lr_reference_specific": lr_reference_specific,
            "reference_specific_lr": lr_value if lr_reference_specific else None,
            "lr_proxy": basic_lr_value,
            "basic_lr": basic_lr_value,
            "pg_lr": pg_lr_value,
            "rmp": rmp_value,
            "random_match_probability": rmp_value,
            "cpi": cpi_value,
            "num_loci": num_loci,
            "freq_source": out.get("freq_source"),
            "ratio": ratio_value,
            "contributor_ratio": contributor_ratio,
            "contributor_proportions": contributor_proportions,
            "contributor_stats": contributor_stats,
            "contributor_genotypes": contributor_genotypes,
            "reference_comparison": reference_comparison,
            "case_conclusion": case_conclusion,
            "advanced_interpretation": out.get("advanced_interpretation"),
            "estimated_min_contributors": (
                (out.get("advanced_interpretation") or {})
                .get("number_of_contributors", {})
                .get("estimated_min_contributors")
            ),
            "bayesian_model_stats": pg_enhanced_out.get("bayesian_model_stats"),
            "gamma_model_stats": pg_enhanced_out.get("gamma_model_stats"),
            "dropout_model_stats": pg_enhanced_out.get("dropout_model_stats"),
            "population_model_stats": pg_enhanced_out.get("population_model_stats"),
            "coverage_fit": pg_enhanced_out.get("coverage_fit"),
            "locus_fit_summary": pg_enhanced_out.get("locus_fit_summary"),
            "locus_lr_contributions": pg_enhanced_out.get("pg_lr_locus_rows"),
            "pg_convergence": pg_enhanced_out.get("convergence"),
            "grid_pg_summary": out.get("grid_pg_summary"),
            "grid_pg_meta": out.get("grid_pg_meta"),
            "frequency_coverage": {
                "input_loci": input_num_loci,
                "supported_loci": num_loci,
                "excluded_loci": list(frequency_support["coverage"].excluded_loci) if frequency_support else [],
                "supported_locus_names": list(frequency_support["coverage"].supported_loci) if frequency_support else [],
                "skipped_empty_frequency_loci": list(frequency_support["coverage"].skipped_empty_loci) if frequency_support else [],
                "missing_loci": list(frequency_support["coverage"].missing_loci) if frequency_support else [],
                "missing_alleles": list(frequency_support["coverage"].missing_alleles) if frequency_support else [],
            },
            "analysis_parameters": {
                "application": "InferMix",
                "basic": {
                    "theta": theta,
                    "defense_hypothesis": hyp.defense,
                    "uaf_db_size": uaf_db_size,
                    "frag_mode": frag_mode,
                    "input_loci": input_num_loci,
                    "loci_with_frequency_support": num_loci,
                    "loci_excluded_from_frequency_models": (
                        len(frequency_support["coverage"].excluded_loci) if frequency_support else 0
                    ),
                    "lr_method": lr_method,
                    "lr_reference_specific": lr_reference_specific,
                    "lr_proxy": basic_lr_value,
                    "lr_active": lr_value,
                },
                "files": {
                    "mixture_file": mixture_filename,
                    "reference_file": reference_filename,
                    "reference_source": "uploaded_reference" if has_uploaded_suspect else None,
                    "frequency_file": frequency_filename,
                    "frequency_source": "uploaded_json",
                },
                "enhanced_pg": {
                    "enabled": run_pg_enhanced_flag,
                    "K_mode": pg_enh_k_choice,
                    "K": pg_enh_k if isinstance(pg_enh_k, int) else None,
                    "selected_K": selected_pg_k,
                    "selection_mode": pg_enhanced_out.get("selection_mode"),
                    "model_selection": pg_enhanced_out.get("model_selection"),
                    "auto_k_candidates": (pg_enhanced_out.get("model_selection") or {}).get("candidate_Ks"),
                    "auto_k_candidate_source": (pg_enhanced_out.get("model_selection") or {}).get("candidate_source"),
                    "pg_lr": pg_lr_value,
                    "pg_lr_method": pg_enhanced_out.get("pg_lr_method"),
                    "pg_lr_loci_used": pg_enhanced_out.get("pg_lr_loci_used"),
                    "iterations": pg_enh_iters,
                    "burn_in": pg_enh_burn,
                    "thin": pg_enh_thin,
                    "seed": pg_enh_seed,
                    "chains": pg_enh_chains,
                    "convergence": pg_enhanced_out.get("convergence"),
                },
                "grid_pg": {
                    "enabled": run_grid_pg_flag,
                    "kappa": grid_kappa,
                    "refined": bool((out.get("grid_pg_meta") or {}).get("refined")),
                    "rho_grid": resolved_grid_rho,
                    "d_grid": resolved_grid_d,
                    "r_in_grid": resolved_grid_rin,
                    "delta_grid": resolved_grid_delta,
                    "grid_points_per_locus": len(resolved_grid_rho) * len(resolved_grid_d) * len(resolved_grid_rin) * len(resolved_grid_delta) if run_grid_pg_flag else 0,
                },
            },
            
            # Nested mixture object
            "mixture": {
                "contributors": contributors,
                "num_loci": num_loci,
                "input_num_loci": input_num_loci,
                "table": mixture_df.to_dict(orient="records"),
                "curve": []
            },
            
            # Locus summary (needed for the table)
            "locus_summary": [],
            
            # PG results
            "pg_enhanced": out.get("pg_enhanced"),
            "pg_enhanced_error": out.get("pg_enhanced_error"),
            "grid_pg": out.get("grid_pg"),
            "grid_pg_error": out.get("grid_pg_error"),
            
            # Metadata
            "qc_policy": out.get("qc_policy"),
            "suspect_used": suspect_used_recs,
            "warnings": warnings_list
        }

        # Add mixture curve data
        if "Proportion" in mixture_df.columns:
            for locus, grp in mixture_df.groupby("Locus"):
                max_prop = grp["Proportion"].max()
                if max_prop is not None and not pd.isna(max_prop):
                    formatted_results["mixture"]["curve"].append({
                        "Locus": locus,
                        "MaxProp": float(max_prop)
                    })

        # Add locus summary data
        if "Coverage" in mixture_df.columns and "Allele" in mixture_df.columns:
            supported_loci = set(frequency_support["coverage"].supported_loci) if frequency_support else set()
            for locus, grp in mixture_df.groupby("Locus"):
                formatted_results["locus_summary"].append({
                    "name": locus,
                    "locus": locus,
                    "alleles": grp["Allele"].tolist(),
                    "total_coverage": float(grp["Coverage"].sum()),
                    "max_coverage": float(grp["Coverage"].max()),
                    "mean_coverage": float(grp["Coverage"].mean()),
                    "frequency_supported": str(locus) in supported_loci,
                })

        # Convert to JSON-safe format
        safe_out = make_json_safe(formatted_results)
        send_progress(
            98,
            "Formatting final results",
            step="finalize",
            detail="Preparing frontend-ready summaries, result tables, and export data.",
        )
        send_progress(
            100,
            "Analysis complete!",
            step="finalize",
            detail="All analysis steps finished and the result payload is ready for display.",
            status="completed",
        )
        return jsonify(safe_out)

    except ValueError as exc:
        send_progress(
            100,
            "Analysis failed",
            step="error",
            detail=str(exc),
            status="error",
        )
        return jsonify({"error": str(exc)}), 400
    except Exception as exc:
        send_progress(
            100,
            "Analysis failed",
            step="error",
            detail=str(exc),
            status="error",
        )
        return jsonify({"error": f"Server error: {exc}"}), 500

###############################################################################
# 6. PLOTTING ENDPOINT - WITH IMPROVED COLOR SCHEMES
###############################################################################

@app.route("/api/plot", methods=["POST"])
def plot():
    """
    Generate analysis plots through the shared R renderer.
    """

    try:
        payload = _require_json_payload()
        kind = payload.get("kind")
        data = payload.get("data") or {}
        if not isinstance(data, dict):
            raise BadRequest(description="Plot payload field 'data' must be an object.")
        requested_width = payload.get("width")
        requested_height = payload.get("height")

        if not kind:
            return jsonify({"error": "Missing 'kind' in plot request"}), 400

        if kind in ("pg_d_mean", "pg_s_mean", "pg_rho_mean", "pg_r_in_mean"):
            titles = {
                "pg_d_mean": "Dropout (d)",
                "pg_s_mean": "Scale (s)",
                "pg_rho_mean": "Stutter (\u03c1)",
                "pg_r_in_mean": "Drop-in (r_in)",
            }
            samples = data.get("samples") or []
            if not samples:
                return jsonify({"error": "No PG samples"}), 400
            data = {"values": samples, "name": titles.get(kind, kind), "legacy": True}
            kind = "posterior_histogram"

        required = {
            "allele_bars": ("records", "No allele records"),
            "mixture_curve": ("series", "No mixture curve data"),
            "posterior_histogram": (("values", "samples"), "No posterior values"),
            "coverage_fit_scatter": ("records", "No coverage-fit records"),
            "dropout_curve": ("records", "No dropout-profile records"),
            "locus_lr_contributions": ("rows", "No locus LR rows"),
        }
        requirement = required.get(kind)
        if requirement:
            keys, error_message = requirement
            if isinstance(keys, tuple):
                if not any(data.get(key) for key in keys):
                    return jsonify({"error": error_message}), 400
            elif not data.get(keys):
                return jsonify({"error": error_message}), 400

        default_width, default_height = default_dimensions(kind)
        png_bytes = render_plot_png(
            kind,
            data,
            width_px=_sanitize_plot_dimension(requested_width, default_width),
            height_px=_sanitize_plot_dimension(requested_height, default_height),
            dpi=150,
        )
        buf = io.BytesIO(png_bytes)
        buf.seek(0)
        return send_file(buf, mimetype="image/png")

    except (BadRequest, UnsupportedMediaType, RequestEntityTooLarge):
        raise
    except RPlotRendererError as exc:
        return jsonify({"error": f"Plot error: {exc}"}), 500
    except Exception as exc:
        return jsonify({"error": f"Plot error: {exc}"}), 500

###############################################################################
# 7. REPORT GENERATION (PDF)
###############################################################################

@app.route("/api/report", methods=["POST"])
def generate_pdf_report():
    """
    Generate a full PDF report using the JSON results
    from the analysis.
    """
    try:
        payload = _require_json_payload()
        results = payload.get("results")
        if not isinstance(results, dict) or not results:
            return jsonify({"error": "Missing 'results'"}), 400

        # The report generator expects a dictionary of results.
        buf = generate_report(results)
        buf.seek(0)

        return send_file(
            buf,
            as_attachment=True,
            download_name="InferMix_Report.pdf",
            mimetype="application/pdf"
        )

    except (BadRequest, UnsupportedMediaType, RequestEntityTooLarge):
        raise
    except Exception as exc:
        return jsonify({"error": f"Report generation failed: {exc}"}), 500

###############################################################################
# 8. DECONVOLUTION ROUTE
###############################################################################

@app.route("/api/deconvolution", methods=["POST"])
def deconvolution():
    """
    Deconvolution endpoint — returns contributor genotype summaries when PG output
    is available, plus ranked observed alleles within locus.
    """
    try:
        payload = _require_json_payload()
        results = payload.get("results") or {}
        if results and not isinstance(results, dict):
            raise BadRequest(description="Deconvolution field 'results' must be an object.")
        table = payload.get("table") or (results.get("mixture", {}) if isinstance(results, dict) else {}).get("table") or []
        if not table:
            return jsonify({"error": "No mixture table provided"}), 400
        _require_json_table_rows(table, label="Deconvolution table")

        df = pd.DataFrame(table)
        _require_columns(df, ["Locus", "Allele", "Coverage"], "Deconvolution table")

        ranked_rows = _rank_alleles_for_deconvolution(df)
        contributor_rows = _build_contributor_deconvolution_rows(results, df)
        contributor_stats = results.get("contributor_stats") if isinstance(results, dict) else None

        # Deterministic coverage-based deconvolution (works even without PG).
        # Reuse the mixture proportion already estimated during analysis when present.
        minor_fraction = None
        estimated_contributors = None
        if isinstance(results, dict):
            advanced = results.get("advanced_interpretation") or {}
            minor_fraction = (
                (advanced.get("mixture_proportions") or {}).get("minor_proportion")
            )
            estimated_contributors = (
                (advanced.get("number_of_contributors") or {}).get("estimated_min_contributors")
            )
        # The deterministic attribution is a two-person model; pass the contributor
        # estimate so it declines rather than forcing a Major/Minor split on a K>2 mixture.
        deterministic = deterministic_deconvolution(
            df,
            minor_fraction=minor_fraction,
            estimated_contributors=estimated_contributors,
        )

        # Chart-ready payloads for client-side (Chart.js) rendering.
        weight_chart = []
        for row in (contributor_stats or []):
            label = row.get("contributor")
            weight = _safe_num(row.get("mean_weight"))
            if label is not None and weight is not None:
                weight_chart.append({"contributor": label, "weight": weight})

        charts = {
            "contributor_weights": weight_chart,
            "locus_contributor_coverage": deterministic.get("chart", []),
            "allele_ranking": [
                {
                    "Locus": r["Locus"],
                    "Allele": r["Allele"],
                    "Coverage": r["Coverage"],
                    "Proportion": r["Proportion"],
                    "Rank": r["Rank"],
                }
                for r in ranked_rows
            ],
        }

        if contributor_rows:
            mode = "contributor_pg"
        elif deterministic.get("available"):
            mode = "deterministic"
        else:
            mode = "ranked_alleles"

        out = {
            "mode": mode,
            "summary": {
                "loci": int(df["Locus"].nunique()),
                "contributors": len(contributor_stats or []),
                "deterministic_agreement": (deterministic.get("summary") or {}).get(
                    "agreement_with_mixture_proportion"
                ),
                "assumed_minor_proportion": deterministic.get("assumed_minor_proportion"),
            },
            "contributor_stats": contributor_stats or [],
            "contributor_table": contributor_rows,
            "deterministic": deterministic,
            "allele_ranking": ranked_rows,
            "charts": charts,
        }

        return jsonify({"deconvolution": make_json_safe(out)})

    except (BadRequest, UnsupportedMediaType, RequestEntityTooLarge):
        raise
    except Exception as exc:
        return jsonify({"error": f"Deconvolution failed: {exc}"}), 500

###############################################################################
# 9. SESSION MANAGEMENT ENDPOINTS
###############################################################################

@app.route("/api/save_session", methods=["POST"])
def save_session():
    """Save session state to file."""
    try:
        payload = _require_json_payload(max_bytes=MAX_SESSION_BODY_BYTES)
        temp_path = f"{SESSION_STATE_PATH}.tmp"
        with open(temp_path, "w", encoding="utf-8") as f:
            json.dump(payload, f, indent=2)
        os.replace(temp_path, SESSION_STATE_PATH)
        return jsonify({"status": "ok", "message": "Session saved successfully"})
    except (BadRequest, UnsupportedMediaType, RequestEntityTooLarge):
        raise
    except Exception as e:
        return jsonify({"error": f"Failed to save session: {e}"}), 500

@app.route("/api/load_session", methods=["GET"])
def load_session():
    """Load session state from file."""
    try:
        if not os.path.exists(SESSION_STATE_PATH):
            return jsonify({"state": None, "message": "No saved session found"})
        if os.path.getsize(SESSION_STATE_PATH) > MAX_SESSION_BODY_BYTES:
            raise RequestEntityTooLarge(
                description="Saved session exceeds the maximum allowed size."
            )
        with open(SESSION_STATE_PATH, encoding="utf-8") as f:
            return jsonify({"state": json.load(f), "message": "Session loaded successfully"})
    except RequestEntityTooLarge:
        raise
    except Exception as e:
        return jsonify({"error": f"Failed to load session: {e}"}), 500

###############################################################################
# 10. QC VALIDATION ENDPOINT
###############################################################################

@app.route("/api/qc_mixture", methods=["POST"])
def qc_mixture():
    """Validate mixture file quality."""
    file = request.files.get("file")
    if not file:
        return jsonify({"error": "No file uploaded"}), 400

    df = None

    try:
        # Use the same sanitized filename the validator derives so the extension
        # gate cannot disagree with validation on crafted filenames.
        name = _validate_upload_file(
            file, label="QC mixture", allowed_extensions=ALLOWED_TABLE_EXTENSIONS
        ).lower()
        try:
            file.stream.seek(0)
        except Exception:
            pass
        if name.endswith(".csv"):
            df = pd.read_csv(file)
        elif name.endswith(".xlsx"):
            df = pd.read_excel(file, sheet_name=0, engine="openpyxl")
        else:
            return jsonify({"error": "Unsupported file type"}), 400

        required = {"Locus", "Allele", "Coverage"}
        missing = list(required - set(df.columns))

        warnings = []

        if missing:
            warnings.append(f"Missing columns: {missing}")

        if "Coverage" in df.columns and df["Coverage"].max() < 50:
            warnings.append("Low coverage (<50) - consider resequencing")

        if "Locus" in df.columns and df["Locus"].nunique() < 10:
            warnings.append("Low number of loci - may affect analysis reliability")

        return jsonify({
            "valid": True if not missing else False,
            "warnings": warnings,
            "loci_count": df["Locus"].nunique() if "Locus" in df.columns else 0,
            "total_alleles": len(df) if "Allele" in df.columns else 0
        })

    except Exception as e:
        return jsonify({"error": f"File validation failed: {e}"}), 500

###############################################################################
# 11. LOCUS SUMMARY
###############################################################################

@app.route("/api/get-locus-summary", methods=["POST"])
def get_locus_summary():
    """
    Generate a per-locus summary table for the mixture dataset.
    """
    try:
        payload = _require_json_payload()
        table = payload.get("table") or []
        if not table:
            return jsonify({"error": "No data provided"}), 400
        _require_json_table_rows(table, label="Locus summary table")

        df = pd.DataFrame(table)
        _require_columns(df, ["Locus", "Allele", "Coverage"], "Locus summary")

        summary = []
        for locus, grp in df.groupby("Locus"):
            entry = {
                "Locus": locus,
                "NumAlleles": int(grp["Allele"].nunique()),
                "TotalCoverage": float(grp["Coverage"].sum()),
                "MaxCoverage": float(grp["Coverage"].max()),
                "MeanCoverage": float(grp["Coverage"].mean()),
            }
            summary.append(entry)

        return jsonify({"locus_summary": summary})

    except (BadRequest, UnsupportedMediaType, RequestEntityTooLarge):
        raise
    except Exception as exc:
        return jsonify({"error": f"Locus summary failed: {exc}"}), 500

###############################################################################
# 12. EXPORT MIXTURE XLSX
###############################################################################

@app.route("/api/export-xlsx", methods=["POST"])
def export_xlsx():
    """
    Export mixture data table to XLSX.
    """
    try:
        payload = _require_json_payload()
        table = payload.get("table") or []
        if not table:
            return jsonify({"error": "No table provided"}), 400
        _require_json_table_rows(table, label="Export table")

        df = pd.DataFrame(table)
        df = _sanitize_excel_export_frame(df)
        buf = io.BytesIO()
        try:
            import xlsxwriter  # noqa: F401
            writer_engine = "xlsxwriter"
            writer_kwargs = {
                "engine_kwargs": {"options": {"strings_to_formulas": False, "strings_to_urls": False}}
            }
        except ImportError:
            writer_engine = "openpyxl"
            writer_kwargs = {}

        with pd.ExcelWriter(buf, engine=writer_engine, **writer_kwargs) as writer:
            df.to_excel(writer, sheet_name="Mixture_Data", index=False)
            
            # Get workbook and worksheet objects for formatting
            worksheet = writer.sheets["Mixture_Data"]
            if writer_engine == "xlsxwriter":
                workbook = writer.book
                header_format = workbook.add_format({
                    'bold': True,
                    'text_wrap': True,
                    'valign': 'top',
                    'fg_color': PLOT_COLORS['primary'],
                    'font_color': 'white',
                    'border': 1
                })

                for col_num, value in enumerate(df.columns.values):
                    worksheet.write_string(0, col_num, str(value), header_format)

                for column in df:
                    column_values = df[column].astype(str) if not df.empty else pd.Series(dtype=str)
                    value_width = int(column_values.map(len).max()) if not column_values.empty else 0
                    column_width = min(max(value_width, len(str(column))), 60)
                    col_idx = df.columns.get_loc(column)
                    worksheet.set_column(col_idx, col_idx, column_width)
            else:
                from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
                from openpyxl.utils import get_column_letter

                header_fill = PatternFill(fill_type="solid", fgColor=PLOT_COLORS["primary"].lstrip("#"))
                header_font = Font(bold=True, color="FFFFFF")
                header_alignment = Alignment(vertical="top", wrap_text=True)
                header_border = Border(
                    left=Side(style="thin"),
                    right=Side(style="thin"),
                    top=Side(style="thin"),
                    bottom=Side(style="thin"),
                )

                for col_num, value in enumerate(df.columns.values, start=1):
                    cell = worksheet.cell(row=1, column=col_num)
                    cell.value = str(value)
                    cell.fill = header_fill
                    cell.font = header_font
                    cell.alignment = header_alignment
                    cell.border = header_border

                for idx, column in enumerate(df.columns, start=1):
                    column_values = df[column].astype(str) if not df.empty else pd.Series(dtype=str)
                    value_width = int(column_values.map(len).max()) if not column_values.empty else 0
                    column_width = min(max(value_width, len(str(column))), 60)
                    worksheet.column_dimensions[get_column_letter(idx)].width = column_width + 2

        buf.seek(0)
        return send_file(
            buf,
            as_attachment=True,
            download_name="Mixture_Data.xlsx",
            mimetype="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet"
        )

    except (BadRequest, UnsupportedMediaType, RequestEntityTooLarge):
        raise
    except Exception as exc:
        return jsonify({"error": f"XLSX export failed: {exc}"}), 500

###############################################################################
# 13. STATIC FILES
###############################################################################

@app.route("/")
def index():
    """Serve the main application page"""
    return send_from_directory(app.static_folder, "index.html")

@app.route("/<path:path>")
def serve_static(path):
    """Serve all static files (CSS, JS, etc.)"""
    return send_from_directory(app.static_folder, path)

@app.route("/api/template/<name>")
def download_template(name):
    """Serve template files for download"""
    filename = TEMPLATE_FILES.get(str(name).strip().lower())
    if not filename:
        return jsonify({"error": "Unknown template name"}), 404
    return send_from_directory(TEMPLATES_DIR, filename, as_attachment=True, download_name=filename)

###############################################################################
# 14. SOCKETIO EVENT HANDLERS
###############################################################################

@socketio.on('connect')
def handle_connect():
    print('Client connected')
    emit('connected', {'data': 'Connected to InferMix Server'})

@socketio.on('disconnect')
def handle_disconnect():
    print('Client disconnected')

###############################################################################
# 15. HEALTH CHECK ENDPOINT
###############################################################################

@app.route("/api/health", methods=["GET"])
def health_check():
    """Health check endpoint for monitoring"""
    return jsonify({
        "status": "healthy",
        "timestamp": time.time(),
        "version": "1.0.0"
    })

###############################################################################
# 16. APP BOOTSTRAP
###############################################################################

if __name__ == "__main__":
    host = os.environ.get("HOST", "127.0.0.1")
    port = int(os.environ.get("PORT", 5000))
    debug_mode = str(os.environ.get("FLASK_DEBUG", "0")).lower() in {"1", "true", "yes", "on"}
    display_host = "localhost" if host in {"0.0.0.0", "::"} else host
    print(f"Starting InferMix Server on port {port}")
    print(f"Static folder: {app.static_folder}")
    print(f"Access the app at: http://{display_host}:{port}")
    print(f"Plot colors configured: {list(PLOT_COLORS.keys())}")
    socketio.run(app, host=host, port=port, debug=debug_mode)
