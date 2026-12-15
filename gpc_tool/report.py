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
