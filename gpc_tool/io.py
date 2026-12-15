"""Reading raw GPC exports.

Handles the ASTRA-style multi-section export, e.g.

    differential refractive index data:
    time (min),differential refractive index (RIU)
    0.0052,5.23e-08
    ...
    <blank line>
    Auto-inject Signal:
    time (min),Auto-inject Signal
    0,1

and falls back to any plain two-column numeric CSV (time, signal).
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np


@dataclass
class Run:
    name: str                  # label used in tables and plots
    path: Path
    time: np.ndarray           # minutes, as exported
    signal: np.ndarray         # dRI (RIU), as exported
    sections: dict = field(default_factory=dict)  # every section found in the file


def _is_number(s: str) -> bool:
    try:
        float(s)
        return True
    except ValueError:
        return False


def _parse_sections(text: str) -> dict[str, np.ndarray]:
    """Split an export into {section title: Nx2 array}."""
    sections: dict[str, list] = {}
    title = "data"
    for raw in text.splitlines():
        line = raw.strip()
        if not line:
            continue
        parts = [p.strip() for p in line.split(",")]
        if len(parts) >= 2 and _is_number(parts[0]) and _is_number(parts[1]):
            sections.setdefault(title, []).append((float(parts[0]), float(parts[1])))
        elif line.endswith(":") or len(parts) == 1:
            title = line.rstrip(":").strip()          # section title line
        # otherwise a column-header line: skip
    return {k: np.asarray(v, dtype=float) for k, v in sections.items() if v}


def default_label(path: Path) -> str:
    """'TJC-137-Hari_export.csv' -> 'TJC-137-Hari'."""
    stem = path.stem
    stem = re.sub(r"^[0-9a-f]{8}-", "", stem)          # upload prefix, if any
    return re.sub(r"[_ -]?export$", "", stem, flags=re.I)


def read_run(path: str | Path, label: str | None = None) -> Run:
    path = Path(path)
    sections = _parse_sections(path.read_text(encoding="utf-8-sig", errors="replace"))
    if not sections:
        raise ValueError(f"{path.name}: no numeric (time, signal) data found")
    # Prefer the RI section; otherwise take the longest section.
    key = next((k for k in sections if "refractive" in k.lower() or k.lower().startswith("dri")), None)
    if key is None:
        key = max(sections, key=lambda k: len(sections[k]))
    data = sections[key]
    order = np.argsort(data[:, 0])
    return Run(name=label or default_label(path), path=path,
               time=data[order, 0], signal=data[order, 1], sections=sections)


def read_labels(path: str | Path | None) -> dict[str, dict]:
    """Optional sample sheet: CSV with columns file, label[, color]. Keys are file names."""
    if not path:
        return {}
    import pandas as pd
    df = pd.read_csv(path, dtype=str).fillna("")
    df.columns = [c.strip().lower() for c in df.columns]
    if "file" not in df.columns:
        raise ValueError("labels file needs a 'file' column (raw file name) and a 'label' column")
    return {Path(r["file"]).name: dict(r) for _, r in df.iterrows()}


def read_runs(paths, labels_file=None) -> list[Run]:
    labels = read_labels(labels_file)
    runs = []
    for p in paths:
        p = Path(p)
        info = labels.get(p.name, {})
        runs.append(read_run(p, info.get("label") or None))
    return runs
