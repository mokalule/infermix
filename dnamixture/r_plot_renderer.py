"""
R-backed plot renderer for InferMix.

Author: Moses Kalule

This module bridges Python result payloads to a base-R plotting script so the
web UI and PDF report pipeline can share the same plotting implementation.
"""
from __future__ import annotations

import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any

try:
    import numpy as np
except Exception:  # pragma: no cover - numpy is available in the app env
    np = None

__author__ = "Moses Kalule"


R_PLOT_COLORS = {
    "primary": "#2E86AB",
    "secondary": "#A23B72",
    "accent": "#F18F01",
    "success": "#2A9D8F",
    "warning": "#FFC107",
    "danger": "#C0392B",
    "dark": "#1F2937",
    "light": "#F8FAFC",
    "border": "#C7D2DE",
    "muted": "#4B5563",
}

DEFAULT_PLOT_DIMENSIONS = {
    "allele_bars": (1500, 520),
    "mixture_curve": (1250, 520),
    "posterior_histogram": (1250, 520),
    "coverage_fit_scatter": (980, 720),
    "dropout_curve": (1040, 700),
    "locus_lr_contributions": (1280, 620),
    "contributor_ratio": (1320, 360),
    "locus_coverage": (1280, 620),
    "pg_posterior_panels": (1320, 1080),
}

_R_SCRIPT_PATH = Path(__file__).with_name("r_plot_renderer.R")


class RPlotRendererError(RuntimeError):
    """Raised when the shared R plot renderer cannot produce a plot."""


def resolve_rscript_binary() -> str | None:
    explicit = os.environ.get("INFERMIX_RSCRIPT")
    if explicit:
        candidate = Path(explicit).expanduser()
        if candidate.is_file():
            return str(candidate)

    candidate_roots = []
    if getattr(sys, "frozen", False):
        candidate_roots.append(Path(sys.executable).resolve().parent)
        meipass = getattr(sys, "_MEIPASS", None)
        if meipass:
            candidate_roots.append(Path(meipass))

    for root in candidate_roots:
        for relative in (
            Path("runtime") / "Rscript",
            Path("runtime") / "Rscript.exe",
            Path("runtime") / "R" / "bin" / "Rscript",
            Path("runtime") / "R" / "bin" / "Rscript.exe",
        ):
            candidate = root / relative
            if candidate.is_file():
                return str(candidate)

    return shutil.which("Rscript")


def _normalize_plot_value(value: Any) -> Any:
    if np is not None:
        if isinstance(value, np.generic):
            return value.item()
        if isinstance(value, np.ndarray):
            return [_normalize_plot_value(item) for item in value.tolist()]

    if isinstance(value, Mapping):
        return {str(key): _normalize_plot_value(item) for key, item in value.items()}

    if isinstance(value, Sequence) and not isinstance(value, (str, bytes, bytearray)):
        return [_normalize_plot_value(item) for item in value]

    if isinstance(value, float):
        if not math.isfinite(value):
            return None
        return value

    if value is None or isinstance(value, (bool, int, str)):
        return value

    try:
        numeric = float(value)
    except Exception:
        return str(value)

    if not math.isfinite(numeric):
        return None
    if numeric.is_integer():
        return int(numeric)
    return numeric


def _to_r_literal(value: Any) -> str:
    value = _normalize_plot_value(value)

    if value is None:
        return "NULL"
    if isinstance(value, bool):
        return "TRUE" if value else "FALSE"
    if isinstance(value, int):
        return str(value)
    if isinstance(value, float):
        return repr(value) if math.isfinite(value) else "NA_real_"
    if isinstance(value, str):
        return json.dumps(value, ensure_ascii=True)
    if isinstance(value, Mapping):
        items = list(value.items())
        if not items:
            return "structure(list(), names=character(0))"
        values = ", ".join(_to_r_literal(item) for _, item in items)
        names = ", ".join(json.dumps(str(key), ensure_ascii=True) for key, _ in items)
        return f"structure(list({values}), names=c({names}))"
    if isinstance(value, Sequence):
        return f"list({', '.join(_to_r_literal(item) for item in value)})"
    return json.dumps(str(value), ensure_ascii=True)


def pixels_for_mm(length_mm: float, dpi: int = 180) -> int:
    return max(1, int(round((float(length_mm) / 25.4) * float(dpi))))


def default_dimensions(kind: str) -> tuple[int, int]:
    return DEFAULT_PLOT_DIMENSIONS.get(str(kind), (1200, 600))


def _build_r_bootstrap(kind: str, data: Any, output_path: str, width_px: int, height_px: int, dpi: int) -> str:
    return "\n".join(
        [
            f"source({json.dumps(str(_R_SCRIPT_PATH), ensure_ascii=True)}, local=TRUE, chdir=TRUE)",
            f"kind <- {json.dumps(str(kind), ensure_ascii=True)}",
            f"plot_data <- {_to_r_literal(data)}",
            f"output_path <- {json.dumps(output_path, ensure_ascii=True)}",
            f"width_px <- as.integer({int(width_px)})",
            f"height_px <- as.integer({int(height_px)})",
            f"dpi <- as.integer({int(dpi)})",
            "render_dnamixture_plot(kind, plot_data, output_path, width_px, height_px, dpi)",
            "",
        ]
    )


def render_plot_png(kind: str, data: Any, width_px: int | None = None, height_px: int | None = None, dpi: int = 150) -> bytes:
    rscript = resolve_rscript_binary()
    if not rscript:
        raise RPlotRendererError(
            "Rscript is not installed or is not available on PATH. "
            "Install R or set INFERMIX_RSCRIPT to a valid Rscript binary."
        )
    if not _R_SCRIPT_PATH.exists():
        raise RPlotRendererError(f"Missing R plot renderer script at {_R_SCRIPT_PATH}.")

    kind = str(kind or "").strip()
    if not kind:
        raise RPlotRendererError("Plot kind is required.")

    if width_px is None or height_px is None:
        default_width, default_height = default_dimensions(kind)
        width_px = width_px or default_width
        height_px = height_px or default_height

    with tempfile.TemporaryDirectory(prefix="dnamixture_rplot_") as temp_dir:
        script_path = os.path.join(temp_dir, "render_plot.R")
        output_path = os.path.join(temp_dir, "plot.png")
        with open(script_path, "w", encoding="utf-8") as handle:
            handle.write(_build_r_bootstrap(kind, data, output_path, width_px, height_px, dpi))

        result = subprocess.run(
            [rscript, "--vanilla", script_path],
            capture_output=True,
            text=True,
            check=False,
            timeout=120,
        )

        if result.returncode != 0:
            stderr = (result.stderr or "").strip()
            stdout = (result.stdout or "").strip()
            details = stderr or stdout or "No stderr was captured from Rscript."
            raise RPlotRendererError(f"R plot renderer failed for '{kind}': {details}")

        if not os.path.exists(output_path):
            raise RPlotRendererError(f"R plot renderer did not create output for '{kind}'.")

        with open(output_path, "rb") as handle:
            return handle.read()
