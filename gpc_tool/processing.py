"""Baseline correction, time alignment, resampling and normalization.

Pipeline for each run (all times in minutes):

1. Time alignment: find the solvent/system marker peak (by default the negative
   dRI peak near total permeation, ~35 min on this column) and move it onto
   ``marker_target``. ``scale`` (default) stretches the time axis by
   target/marker, which is the flow-rate correction: a 1% slower pump makes
   every peak 1% later, not a fixed number of minutes later. ``shift`` adds a
   constant offset instead. The PEG standards runs fit best when scaled
   (see tools/check_peg_standards.py).
2. Resample onto one shared time grid (``window`` and ``step``), so every run has
   identical time points and can sit side by side in one table.
3. Baseline: fit a straight line through two flat regions (before the polymer
   elutes and after the system peak) and subtract it. ``constant`` uses the
   pre-peak region only, like the earlier JMP workflow.
4. Normalize: divide by the polymer peak maximum (peak = 1) or by the area.
"""
from __future__ import annotations

import warnings
from dataclasses import dataclass, asdict, field

import numpy as np
from scipy.signal import savgol_filter

from .io import Run


@dataclass
class Settings:
    # time standardization
    align: str = "scale"                   # "scale" | "shift" | "none" ("marker" = "shift")
    marker_window: tuple = (33.0, 37.5)    # where to look for the system peak
    marker_polarity: str = "negative"      # "negative" (dip) | "positive"
    marker_target: float = 35.0            # aligned time of the marker (min)
    max_shift: float = 1.0                 # refuse runs whose marker is further than this from target (min)
    window: tuple = (10.0, 40.0)           # output time range (min)
    step: float = 0.008772                 # output grid spacing (min); native ASTRA step
    # baseline
    baseline: str = "linear"               # "linear" | "constant" | "none"
    baseline_pre: tuple = (11.5, 14.0)
    baseline_post: tuple = (37.5, 40.0)
    # normalization
    normalize: str = "peak"                # "peak" | "area" | "none"
    peak_window: tuple = (15.0, 28.0)      # polymer peak search / integration range
    mw_limits: tuple = (16.0, 28.0)        # Mn/Mw integration limits (inside the PEG standards, 15.85-28.77 min)
    # optional smoothing of the output trace (0 = off)
    smooth_min: float = 0.0                # Savitzky-Golay window width in minutes

    @classmethod
    def from_dict(cls, d: dict) -> "Settings":
        s = cls()
        for k, v in d.items():
            if not hasattr(s, k):
                raise KeyError(f"unknown setting '{k}'")
            default = getattr(s, k)
            setattr(s, k, tuple(v) if isinstance(default, tuple) else type(default)(v))
        return s

    def to_dict(self) -> dict:
        return asdict(self)


@dataclass
class Result:
    run: Run
    time: np.ndarray            # aligned common grid
    raw: np.ndarray             # resampled raw dRI on the grid
    baseline: np.ndarray
    corrected: np.ndarray       # raw - baseline (RIU)
    normalized: np.ndarray
    info: dict = field(default_factory=dict)


def _odd(n: int) -> int:
    n = max(int(n), 5)
    return n if n % 2 else n + 1


def find_marker(t: np.ndarray, y: np.ndarray, s: Settings) -> tuple[float | None, float]:
    """Return (marker time, prominence in noise units). Sub-sample precision by parabola fit."""
    sel = (t >= s.marker_window[0]) & (t <= s.marker_window[1])
    if sel.sum() < 15:
        return None, 0.0
    dt = np.median(np.diff(t))
    ys = savgol_filter(y, _odd(0.25 / dt), 3)       # ~0.25 min smoothing for locating only
    seg = ys[sel] if s.marker_polarity == "positive" else -ys[sel]
    i = int(np.argmax(seg))
    if i == 0 or i == len(seg) - 1:
        return None, 0.0                            # extremum on the window edge: no real peak
    idx = np.where(sel)[0][i]
    y0, y1, y2 = (ys[idx - 1], ys[idx], ys[idx + 1])
    denom = y0 - 2 * y1 + y2
    frac = 0.5 * (y0 - y2) / denom if denom != 0 else 0.0
    t_m = t[idx] + float(np.clip(frac, -1, 1)) * dt
    noise = np.std(y[sel] - ys[sel]) or 1e-30
    prominence = (seg[i] - np.median(seg)) / noise
    return t_m, float(prominence)


def _mean_in(t, y, win):
    m = (t >= win[0]) & (t <= win[1]) & ~np.isnan(y)
    return (float(np.mean(t[m])), float(np.mean(y[m])), float(np.std(y[m]))) if m.any() else None


def process_run(run: Run, s: Settings) -> Result:
    t, y = run.time, run.signal
    info: dict = {"label": run.name, "file": run.path.name}

    # 1. time alignment
    shift, scale = 0.0, 1.0
    if s.align in ("scale", "shift", "marker"):
        t_m, prom = find_marker(t, y, s)
        info["marker_time_raw"] = t_m
        info["marker_prominence"] = prom
        if t_m is None or prom < 5:
            warnings.warn(f"{run.name}: no clear system peak in {s.marker_window} min; not shifted")
        elif abs(s.marker_target - t_m) > s.max_shift:
            warnings.warn(f"{run.name}: marker at {t_m:.3f} min needs a {s.marker_target - t_m:+.3f} min "
                          f"shift (> max_shift {s.max_shift}); not shifted")
        elif s.align == "scale":
            scale = s.marker_target / t_m
        else:
            shift = s.marker_target - t_m
    info["time_scale"] = scale
    # movement of the system peak itself; with scale, earlier peaks move proportionally less
    info["time_shift_min"] = (s.marker_target - t_m) if (scale != 1.0 or shift != 0.0) else 0.0

    # 2. common grid
    grid = np.arange(s.window[0], s.window[1] + s.step / 2, s.step)
    ta = t * scale + shift
    if grid[0] < ta[0] - s.step or grid[-1] > ta[-1] + s.step:
        warnings.warn(f"{run.name}: output window {s.window} runs past the data; padded with NaN")
    # points within one step of the data ends are held at the end value; beyond that, NaN
    raw = np.interp(grid, ta, y, left=np.nan, right=np.nan)
    edge = (np.isnan(raw)) & (grid >= ta[0] - s.step) & (grid <= ta[-1] + s.step)
    raw[edge] = np.interp(grid[edge], ta, y)

    # 3. baseline
    pre = _mean_in(grid, raw, s.baseline_pre)
    post = _mean_in(grid, raw, s.baseline_post)
    if s.baseline == "linear" and pre and post:
        slope = (post[1] - pre[1]) / (post[0] - pre[0])
        base = pre[1] + slope * (grid - pre[0])
    elif s.baseline in ("linear", "constant") and pre:
        if s.baseline == "linear":
            warnings.warn(f"{run.name}: no data in post-baseline window; using constant baseline")
        base = np.full_like(grid, pre[1])
    else:
        base = np.zeros_like(grid)
    corr = raw - base
    info["baseline_noise_RIU"] = pre[2] if pre else np.nan

    if s.smooth_min > 0:
        good = ~np.isnan(corr)
        corr[good] = savgol_filter(corr[good], _odd(s.smooth_min / s.step), 3)

    # 4. normalization
    pk = (grid >= s.peak_window[0]) & (grid <= s.peak_window[1])
    ipk = np.where(pk)[0][np.nanargmax(corr[pk])]
    info["peak_time_min"] = float(grid[ipk])
    info["peak_height_RIU"] = float(corr[ipk])
    area = float(np.trapezoid(np.nan_to_num(corr[pk]), grid[pk]))
    info["peak_area_RIU_min"] = area
    info["signal_to_noise"] = float(corr[ipk] / pre[2]) if pre and pre[2] > 0 else np.nan
    if s.normalize == "peak":
        norm = corr / corr[ipk]
    elif s.normalize == "area":
        norm = corr / area
    else:
        norm = corr.copy()
    return Result(run, grid, raw, base, corr, norm, info)


def process_batch(runs, s: Settings) -> list[Result]:
    return [process_run(r, s) for r in runs]
