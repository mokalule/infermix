# -*- mode: python ; coding: utf-8 -*-
from __future__ import annotations

import os
import sys
from pathlib import Path

from PyInstaller.utils.hooks import collect_dynamic_libs, collect_submodules


APP_NAME = "InferMix"
PROJECT_ROOT = Path(SPECPATH).resolve().parents[1]


def walk_data_tree(root: Path, target_prefix: str) -> list[tuple[str, str]]:
    collected: list[tuple[str, str]] = []
    for path in root.rglob("*"):
        if not path.is_file():
            continue
        relative_parent = path.relative_to(root).parent
        destination = Path(target_prefix) / relative_parent
        collected.append((str(path), str(destination)))
    return collected


datas = [
    (str(PROJECT_ROOT / "dnamixture" / "r_plot_renderer.R"), "dnamixture"),
]
datas += walk_data_tree(PROJECT_ROOT / "app" / "static", "app/static")

bundle_rscript = os.environ.get("INFERMIX_BUNDLE_RSCRIPT")
if bundle_rscript and Path(bundle_rscript).is_file():
    datas.append((bundle_rscript, "runtime"))

bundle_r_dir = os.environ.get("INFERMIX_BUNDLE_R_DIR")
if bundle_r_dir and Path(bundle_r_dir).is_dir():
    datas += walk_data_tree(Path(bundle_r_dir), "runtime/R")

hiddenimports = sorted(
    set(
        ["dnamixture_rust"]
        + collect_submodules("eventlet")
        + collect_submodules("engineio")
        + collect_submodules("socketio")
    )
)

binaries = collect_dynamic_libs("dnamixture_rust")

a = Analysis(
    [str(PROJECT_ROOT / "desktop_launcher.py")],
    pathex=[str(PROJECT_ROOT)],
    binaries=binaries,
    datas=datas,
    hiddenimports=hiddenimports,
    hookspath=[],
    hooksconfig={},
    runtime_hooks=[],
    excludes=[],
    noarchive=True,
)

pyz = PYZ(a.pure)

exe = EXE(
    pyz,
    a.scripts,
    [],
    exclude_binaries=True,
    name=APP_NAME,
    debug=False,
    bootloader_ignore_signals=False,
    strip=False,
    upx=False,
    console=False,
)

coll = COLLECT(
    exe,
    a.binaries,
    a.zipfiles,
    a.datas,
    strip=False,
    upx=False,
    name=APP_NAME,
)

if sys.platform == "darwin":
    app = BUNDLE(
        coll,
        name=f"{APP_NAME}.app",
        bundle_identifier="com.infermix.desktop",
    )
