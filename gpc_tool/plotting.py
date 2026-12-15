"""Overlay plots in the lab slide style: normalized RI vs aligned elution time."""
from __future__ import annotations

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

# Colour order taken from the lead-formulations slide (reference first, in grey).
PALETTE = ["#555555", "#0072B2", "#D55E00", "#009E73", "#CC79A7",
           "#E69F00", "#56B4E9", "#882255", "#000000", "#999933"]

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
    "font.size": 13,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "svg.fonttype": "none",       # keep text editable in PowerPoint / Illustrator
})


def overlay(results, path_stem, xlim=(15, 35), colors=None, title=None, styles=None,
            ylabel="Normalized RI signal", xlabel="Aligned elution time (min)"):
    fig, ax = plt.subplots(figsize=(10, 4.6))
    for i, r in enumerate(results):
        c = (colors or {}).get(r.run.name) or PALETTE[i % len(PALETTE)]
        ls = (styles or {}).get(r.run.name) or "-"
        ax.plot(r.time, r.normalized, color=c, lw=2, ls=ls, label=r.run.name)
    ax.set_xlim(*xlim)
    top = max(np.nanmax(r.normalized[(r.time >= xlim[0]) & (r.time <= xlim[1])]) for r in results)
    ax.set_ylim(min(-0.02, ax.get_ylim()[0]), max(1.1, top * 1.05))
    ax.yaxis.grid(True, color="#e6e6e6", lw=0.8)
    ax.set_axisbelow(True)
    ax.spines["left"].set_color("#999999")
    ax.spines["bottom"].set_color("#999999")
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    if title:
        ax.set_title(title, loc="left")
    ax.legend(frameon=False, fontsize=11, loc="upper right")
    fig.tight_layout()
    if path_stem is None:
        return fig
    for ext in ("png", "svg"):
        fig.savefig(f"{path_stem}.{ext}", dpi=300)
    plt.close(fig)


def qc(results, path, settings):
    """One panel per run: raw trace, fitted baseline, baseline windows and marker."""
    n = len(results)
    fig, axes = plt.subplots(n, 1, figsize=(10, 2.4 * n), squeeze=False)
    for ax, r in zip(axes[:, 0], results):
        ax.plot(r.time, r.raw, color="#0072B2", lw=1, label="raw dRI (aligned)")
        ax.plot(r.time, r.baseline, color="#D55E00", lw=1, ls="--", label="baseline")
        for w in (settings.baseline_pre, settings.baseline_post):
            ax.axvspan(*w, color="#009E73", alpha=0.12, lw=0)
        ax.axvspan(*settings.peak_window, color="#999999", alpha=0.06, lw=0)
        if settings.align != "none":
            ax.axvline(settings.marker_target, color="#CC79A7", lw=1, ls=":")
        shift = r.info.get("time_shift_min", 0.0)
        scale = r.info.get("time_scale", 1.0)
        move = (f"system peak {shift:+.3f} min (time x{scale:.4f})" if scale != 1.0
                else f"shift {shift:+.3f} min")
        ax.set_title(f"{r.run.name}   {move}   peak {r.info['peak_time_min']:.2f} min   "
                     f"S/N {r.info['signal_to_noise']:.0f}", loc="left", fontsize=11)
        ax.set_ylabel("dRI (RIU)", fontsize=10)
        lo, hi = np.nanpercentile(r.raw, 1), np.nanmax(r.raw)
        span = hi - lo
        ax.set_ylim(lo - 0.05 * span, lo + 0.15 * span)   # zoom on the baseline
        ax.tick_params(labelsize=9)
    axes[0, 0].legend(frameon=False, fontsize=9, loc="upper right")
    axes[-1, 0].set_xlabel("Aligned elution time (min)")
    fig.tight_layout()
    if path is None:
        return fig
    fig.savefig(path, dpi=150)
    plt.close(fig)
