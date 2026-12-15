"""Measure PEG/PEO standard apex times and the system-peak (dip) time in each
raw standards run, compare with the calibration file, and refit three ways:
raw times, shifted to put each run's dip at 35.0, and scaled by 35.0/dip.

usage: python tools/check_peg_standards.py RAW_DIR [--cal peg_calibration_0p4mLmin.json]
RAW_DIR holds one ASTRA export per vial colour; the file name must contain the
colour (black, blue, yellow, green, red, white).
"""
import argparse, glob, json, os, sys
import numpy as np
from scipy.signal import savgol_filter

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from gpc_tool.io import read_run
from gpc_tool.processing import find_marker, Settings

COLOURS = ["black", "blue", "yellow", "green", "red", "white"]


def apex(t, y, guess, half=0.35):
    """Apex near `guess` by parabola through the smoothed maximum."""
    dt = np.median(np.diff(t))
    ys = savgol_filter(y, int(0.15 / dt) | 1, 3)
    s = np.where((t >= guess - half) & (t <= guess + half))[0]
    i = s[np.argmax(ys[s])]
    if i in (s[0], s[-1]):
        return float("nan")
    a, b, c = np.polyfit(t[i - 3:i + 4] - t[i], ys[i - 3:i + 4], 2)
    return float(t[i] - b / (2 * a))


def fit(times, logm, order=4):
    p = np.polyfit(times, logm, order)
    pred = np.polyval(p, times)
    err = (10 ** pred / 10 ** logm - 1) * 100
    ss = ((logm - pred) ** 2).sum() / ((logm - logm.mean()) ** 2).sum()
    return p[::-1], 1 - ss, float(np.sqrt((err ** 2).mean())), err


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("raw_dir")
    ap.add_argument("--cal", default="peg_calibration_0p4mLmin.json")
    ap.add_argument("--out", help="also write the measured times to this JSON file")
    a = ap.parse_args()
    cal = json.load(open(a.cal))
    files = glob.glob(os.path.join(a.raw_dir, "*.csv"))
    dips, rows = {}, []
    for col in COLOURS:
        f = [x for x in files if col in os.path.basename(x).lower()]
        if not f:
            print(f"no file for {col}")
            continue
        r = read_run(f[0])
        dip, prom = find_marker(r.time, r.signal, Settings())
        dips[col] = dip
        for s in cal["standards"]:
            if s["cap"].lower() == col:
                t_ref = s.get("time_raw", s["time"])
                tm = apex(r.time, r.signal, t_ref)
                rows.append(dict(cap=s["cap"], kit=s["kit"], Mp=s["Mp"], t_cal=t_ref, t_raw=tm, dip=dip,
                                 t_shift=tm - (dip - 35.0), t_scale=tm * 35.0 / dip))
        print(f"{col:7s} system dip {dip:.3f} min (prominence {prom:.0f} x noise)")
    d = np.array(list(dips.values()))
    print(f"dip mean {d.mean():.3f}, range {d.min():.3f}-{d.max():.3f} min\n")
    rows.sort(key=lambda r: r["t_raw"])
    print(f"{'cap':7s}{'Mp':>9s}{'t_file':>9s}{'t_raw':>9s}{'diff':>8s}{'t_shift':>9s}{'t_scale':>9s}")
    for r in rows:
        print(f"{r['cap']:7s}{r['Mp']:9.0f}{r['t_cal']:9.3f}{r['t_raw']:9.3f}"
              f"{r['t_raw'] - r['t_cal']:8.3f}{r['t_shift']:9.3f}{r['t_scale']:9.3f}")
    lm = np.log10([r["Mp"] for r in rows])
    for key in ("t_raw", "t_shift", "t_scale"):
        c, r2, rms, err = fit(np.array([r[key] for r in rows]), lm)
        print(f"\nfit vs {key}: R2 {r2:.6f}, RMS error {rms:.2f}%, max |error| {abs(err).max():.1f}%")
        print("  coefficients (ascending):", [float(f"{x:.10g}") for x in c])
    if a.out:
        with open(a.out, "w") as fh:
            json.dump(dict(dips=dips, rows=rows), fh, indent=1)


if __name__ == "__main__":
    main()
