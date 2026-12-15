"""Check gpc_tool against the hand-normalized JMP set ('Normalized leading in vivo candidates.jrp').

Usage: python tools/compare_reference.py reference.csv tool_output_folder
reference.csv comes from tools/jrp_to_csv.py; the tool output must have been made from the
same runs' 'Time (min)' and 'dRI (RIU)' columns.
"""
import sys
import numpy as np
import pandas as pd

ref = pd.read_csv(sys.argv[1])
out = sys.argv[2]
for rid, g in ref.groupby("ID", sort=False):
    o = pd.read_csv(f"{out}/runs/{rid}_clean.csv")
    t = g["Time (Horizontal)"].values
    y = np.interp(t, o.time_aligned_min, o.RI_normalized)
    s = (t > 15) & (t < 35)
    d = y[s] - g["RI (Normalized)"].values[s]
    print(f"{rid:12s} max |difference| {np.abs(d).max():.4f}   rms {np.sqrt(np.mean(d**2)):.4f}  (normalized units, 15-35 min)")
