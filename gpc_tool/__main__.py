"""Command line: python -m gpc_tool RAW_FILES_OR_FOLDERS -o OUTPUT_FOLDER [options]"""
from __future__ import annotations

import argparse
import json
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

from .io import read_runs, read_labels
from .processing import Settings, process_batch
from .calibration import Calibration
from . import plotting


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
            if s.align == "marker" and cal.marker_time is not None and abs(cal.marker_time - s.marker_target) > 1e-6:
                warnings.warn(f"calibration marker_time {cal.marker_time} differs from marker_target "
                              f"{s.marker_target}: molar masses would be offset")
            print(f"Calibration: {cal.name} | {cal.n_standards} standards, R2 {cal.r2:.5f}, "
                  f"RMS error {cal.rms_error_pct:.1f}% | valid {cal.t_range[0]:.2f}-{cal.t_range[1]:.2f} min"
                  if cal.n_standards else f"Calibration: {cal.name}")

        summary, wide, long = [], {"time_aligned_min": results[0].time}, []
        for r in results:
            cols = {"time_aligned_min": r.time, "dRI_raw_RIU": r.raw, "baseline_RIU": r.baseline,
                    "dRI_corrected_RIU": r.corrected, "RI_normalized": r.normalized}
            row = dict(r.info)
            if cal is not None:
                if cal.flow_rate:
                    cols["elution_volume_mL"] = r.time * cal.flow_rate
                lm = cal.log_m(r.time)
                if cal.t_range:   # blank outside the standards: a 4th-order fit turns over there
                    lm = np.where((r.time >= cal.t_range[0]) & (r.time <= cal.t_range[1]), lm, np.nan)
                cols["log10_M_PEG_equiv"] = lm
                row.update(cal.averages(r.time, r.corrected, s.mw_limits))
            pd.DataFrame(cols).to_csv(out / "runs" / f"{r.run.name}_clean.csv", index=False)
            wide[r.run.name] = r.normalized
            long.append(pd.DataFrame({"ID": r.run.name, "time_aligned_min": r.time,
                                      "dRI_corrected_RIU": r.corrected, "RI_normalized": r.normalized}))
            summary.append(row)


    pd.DataFrame(wide).to_csv(out / "gpc_normalized_wide.csv", index=False)
    pd.concat(long).to_csv(out / "gpc_normalized_long.csv", index=False)
    pd.DataFrame(summary).to_csv(out / "gpc_summary.csv", index=False)

    colors = {v.get("label") or k: v.get("color") for k, v in read_labels(a.labels).items() if v.get("color")}
    plotting.overlay(results, out / "gpc_overlay", xlim=xlim, colors=colors,
                     title=a.title or plot_cfg.get("title"))
    plotting.qc(results, out / "gpc_qc.png", s)
    with open(out / "settings_used.json", "w") as fh:
        json.dump({"processing": s.to_dict(), "calibration": a.calibration,
                   "inputs": [str(f) for f in files]}, fh, indent=2)

    show = ["label", "time_shift_min", "peak_time_min", "signal_to_noise"]
    if cal is not None:
        show += ["Mn_g_mol", "Mw_g_mol", "Mp_g_mol", "dispersity"]
    print(pd.DataFrame(summary)[show]
          .to_string(index=False, float_format=lambda x: f"{x:.3f}"))
    for w in caught:
        print(f"WARNING: {w.message}")
    print(f"\nWrote {len(results)} runs to {out.resolve()}")


if __name__ == "__main__":
    main()
