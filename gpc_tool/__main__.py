"""Command line: python -m gpc_tool RAW_FILES_OR_FOLDERS -o OUTPUT_FOLDER [options]

Also works as a plain script (python gpc_tool/__main__.py ...), and if Streamlit
runs this file (for example a Streamlit Cloud app whose main file was set to
gpc_tool/__main__.py), it starts the web app in app.py instead.
"""
from __future__ import annotations

import argparse
import json
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

if __package__:
    from .io import read_runs, read_labels
    from .processing import Settings, process_batch
    from .calibration import Calibration
    from .report import build_tables
    from . import plotting
else:
    # run as a script, not as `python -m gpc_tool`: put the repository root on the path
    # (and drop this folder, whose io.py would shadow the standard library) and import absolutely
    _HERE = Path(__file__).resolve().parent
    _ROOT = _HERE.parent
    sys.path[:] = [x for x in sys.path if Path(x or ".").resolve() != _HERE]
    if str(_ROOT) not in sys.path:
        sys.path.insert(0, str(_ROOT))
    from gpc_tool.io import read_runs, read_labels
    from gpc_tool.processing import Settings, process_batch
    from gpc_tool.calibration import Calibration
    from gpc_tool.report import build_tables
    from gpc_tool import plotting


def _under_streamlit() -> bool:
    try:
        from streamlit.runtime.scriptrunner import get_script_run_ctx
    except Exception:  # noqa: BLE001  (streamlit not installed: plain command line)
        return False
    return get_script_run_ctx(suppress_warning=True) is not None


def _load_config(path):
    if not path:
        return {}
    import tomllib
    with open(path, "rb") as fh:
        return tomllib.load(fh)


def main(argv=None):
    p = argparse.ArgumentParser(prog="gpc_tool", description=__doc__)
    p.add_argument("inputs", nargs="+", help="raw export CSVs, or folders of them")
    p.add_argument("-o", "--out", default="gpc_output", help="output folder")
    p.add_argument("-c", "--config", help="TOML settings file (see example_config.toml)")
    p.add_argument("-l", "--labels", help="CSV with columns file,label[,color] to rename runs")
    p.add_argument("--calibration", help="JSON calibration file (PEG standards) to add molar mass")
    p.add_argument("--no-align", action="store_true", help="skip system-peak alignment (grid only)")
    p.add_argument("--xlim", nargs=2, type=float, help="overlay x range, default 15 35")
    p.add_argument("--title", help="overlay plot title")
    a = p.parse_args(argv)

    cfg = _load_config(a.config)
    s = Settings.from_dict(cfg.get("processing", {}))
    if a.no_align:
        s.align = "none"
    plot_cfg = cfg.get("plot", {})
    xlim = tuple(a.xlim or plot_cfg.get("xlim", (15, 35)))

    files = []
    for item in a.inputs:
        q = Path(item)
        files += sorted(q.glob("*.csv")) if q.is_dir() else [q]
    if not files:
        sys.exit("no input files found")

    out = Path(a.out)
    (out / "runs").mkdir(parents=True, exist_ok=True)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        runs = read_runs(files, a.labels)
        results = process_batch(runs, s)

        cal = None
        if a.calibration:
            cal = Calibration.from_file(a.calibration)
            for msg in cal.mismatch(s):
                warnings.warn(msg)
            print(f"Calibration: {cal.name} | {cal.n_standards} standards, R2 {cal.r2:.5f}, "
                  f"RMS error {cal.rms_error_pct:.1f}% | valid {cal.t_range[0]:.2f}-{cal.t_range[1]:.2f} min"
                  if cal.n_standards else f"Calibration: {cal.name}")

        tables = build_tables(results, s, cal)

    for name, df in tables["runs"].items():
        df.to_csv(out / "runs" / f"{name}_clean.csv", index=False)
    tables["wide"].to_csv(out / "gpc_normalized_wide.csv", index=False)
    tables["long"].to_csv(out / "gpc_normalized_long.csv", index=False)
    tables["summary"].to_csv(out / "gpc_summary.csv", index=False)
    summary = tables["summary"]

    lab = read_labels(a.labels)
    colors = {v.get("label") or k: v.get("color") for k, v in lab.items() if v.get("color")}
    styles = {v.get("label") or k: v.get("linestyle") for k, v in lab.items() if v.get("linestyle")}
    plotting.overlay(results, out / "gpc_overlay", xlim=xlim, colors=colors, styles=styles,
                     title=a.title or plot_cfg.get("title"))
    plotting.qc(results, out / "gpc_qc.png", s)
    with open(out / "settings_used.json", "w") as fh:
        json.dump({"processing": s.to_dict(), "calibration": a.calibration,
                   "inputs": [str(f) for f in files]}, fh, indent=2)

    show = ["label", "time_shift_min", "peak_time_min", "signal_to_noise"]
    if cal is not None:
        show += ["Mn_g_mol", "Mw_g_mol", "Mp_g_mol", "dispersity"]
    print(summary[show]
          .to_string(index=False, float_format=lambda x: f"{x:.3f}"))
    for w in caught:
        print(f"WARNING: {w.message}")
    print(f"\nWrote {len(results)} runs to {out.resolve()}")


if __name__ == "__main__":
    if _under_streamlit():
        import runpy
        runpy.run_path(str(Path(__file__).resolve().parent.parent / "app.py"), run_name="__main__")
    else:
        main()
