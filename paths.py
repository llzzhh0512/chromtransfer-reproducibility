"""Resolve the reproducibility package root and common subfolders.

Override with CHROMTRANSFER_REPRO or CHROMTRANSFER_REDO if the package is moved.
"""

from __future__ import annotations

import os
from pathlib import Path

import matplotlib as mpl
import matplotlib.font_manager as fm


def package_root() -> Path:
    for key in ("CHROMTRANSFER_REPRO", "CHROMTRANSFER_REDO"):
        env = os.environ.get(key)
        if env:
            return Path(env).expanduser().resolve()
    return Path(__file__).resolve().parent


REDO = package_root()
ROOT = REDO
INPUT = REDO / "input"
SOURCE = REDO / "source"
FIGURES = REDO / "figures"
OUTPUT = REDO / "output"
FEATURE_COMPUTE = REDO / "feature_compute"
NOTEBOOKS = REDO / "notebooks"
REG = REDO / "reg"


def setup_arial(font_dir: str | Path | None = None) -> None:
    """Register Arial if available; otherwise keep the default sans-serif stack."""
    candidates = []
    if font_dir is not None:
        candidates.append(Path(font_dir))
    env = os.environ.get("CHROMTRANSFER_FONT_DIR")
    if env:
        candidates.append(Path(env))
    candidates.extend(
        [
            Path("/mnt/Storage/home/wangyiman/anaconda3/fonts"),
            Path.home() / "anaconda3" / "fonts",
            Path("/usr/share/fonts/truetype/msttcorefonts"),
        ]
    )
    for directory in candidates:
        arial = directory / "arial.ttf"
        if not arial.exists():
            continue
        for name in ("arial.ttf", "ariali.ttf", "arialbd.ttf"):
            path = directory / name
            if path.exists():
                fm.fontManager.addfont(str(path))
        mpl.rcParams["font.family"] = "sans-serif"
        mpl.rcParams["font.sans-serif"] = ["arial", "Arial", "DejaVu Sans"]
        break
    mpl.rcParams["pdf.fonttype"] = 42
    mpl.rcParams["ps.fonttype"] = 42
    mpl.rcParams["axes.unicode_minus"] = False
