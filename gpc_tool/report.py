"""Tables shared by the command line and the web app."""
from __future__ import annotations

import numpy as np
import pandas as pd


def run_table(r, cal=None) -> pd.DataFrame:
    cols = {"time_aligned_min": r.time, "dRI_raw_RIU": r.raw, "baseline_RIU": r.baseline,
            "dRI_corrected_RIU": r.corrected, "RI_normalized": r.normalized}
    if cal is not None:
        if cal.flow_rate:
            cols["elution_volume_mL"] = r.time * cal.flow_rate
        lm = cal.log_m(r.time)
        if cal.t_range:   # blank outside the standards: a 4th-order fit turns over there
            lm = np.where((r.time >= cal.t_range[0]) & (r.time <= cal.t_range[1]), lm, np.nan)
        cols["log10_M_PEG_equiv"] = lm
    return pd.DataFrame(cols)


def build_tables(results, settings, cal=None) -> dict:
    """Return {'summary', 'wide', 'long', 'runs': {label: table}}."""
    summary, wide, long, runs = [], {"time_aligned_min": results[0].time}, [], {}
    for r in results:
        row = dict(r.info)
        if cal is not None:
            row.update(cal.averages(r.time, r.corrected, settings.mw_limits))
        runs[r.run.name] = run_table(r, cal)
        wide[r.run.name] = r.normalized
        long.append(pd.DataFrame({"ID": r.run.name, "time_aligned_min": r.time,
                                  "dRI_corrected_RIU": r.corrected, "RI_normalized": r.normalized}))
        summary.append(row)
    return {"summary": pd.DataFrame(summary), "wide": pd.DataFrame(wide),
            "long": pd.concat(long, ignore_index=True), "runs": runs}


def curves_csv(results, layout="wide", time_range=None, cal=None, extra=False, decimals=6) -> pd.DataFrame:
    """Normalized curves ready for JMP, Excel, Origin or Prism.

    wide: Time (min) column, then one column per run, headed with the run name.
    long: Run, Time (min), Normalized RI (JMP "stacked" layout; use Run as the overlay/group column).
    time_range: (start, end) in min to trim to, e.g. the plot axis. extra: add elution volume and
    PEG-equivalent log M columns (needs a calibration).
    """
    t = results[0].time
    keep = np.ones_like(t, bool) if time_range is None else (t >= time_range[0]) & (t <= time_range[1])
    t = t[keep]
    front = {"Time (min)": t}
    if extra and cal is not None:
        if cal.flow_rate:
            front["Elution volume (mL)"] = t * cal.flow_rate
        lm = cal.log_m(t)
        if cal.t_range:
            lm = np.where((t >= cal.t_range[0]) & (t <= cal.t_range[1]), lm, np.nan)
        front["log M (PEG equiv)"] = lm
    if layout == "long":
        parts = [pd.DataFrame({"Run": r.run.name, **front, "Normalized RI": r.normalized[keep]}) for r in results]
        df = pd.concat(parts, ignore_index=True)
    else:
        df = pd.DataFrame({**front, **{r.run.name: r.normalized[keep] for r in results}})
    return df.round(decimals)
