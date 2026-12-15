"""Conventional (PEG-standard) calibration: log10(M) as a polynomial in elution time.

Calibration file (JSON), either form:

  {"type": "polynomial",
   "coefficients": [a0, a1, a2, a3],     # log10(M) = a0 + a1*t + a2*t^2 + a3*t^3
   "valid_range_min": [t_low, t_high],   # standards' elution range (optional)
   "marker_time": 35.0,                  # system-peak time the curve's times refer to
   "name": "PEG, <column>, <date>"}

  {"type": "standards", "order": 4, "marker_time": 35.0, "flow_rate_mL_min": 0.4,
   "standards": [{"time": 18.87, "Mp": 118000}, ...],
   "coefficients": [...]}      # optional: use these instead of refitting

Times are on the aligned axis, so the curve must use the same marker_time and
"alignment" ("scale" or "shift") as the processing settings (the tool checks
this). If the standards were never aligned, set marker_time to the system-peak
time seen in the standards run.
"""
from __future__ import annotations

import json
import warnings
from dataclasses import dataclass

import numpy as np


@dataclass
class Calibration:
    coefficients: np.ndarray            # ascending powers of t
    t_range: tuple | None = None
    marker_time: float | None = None
    name: str = "calibration"
    r2: float | None = None

    flow_rate: float | None = None      # mL/min, to report elution volume
    n_standards: int = 0
    rms_error_pct: float | None = None
    alignment: str | None = None        # how the standards' times were aligned: "scale" | "shift" | None

    @classmethod
    def from_file(cls, path) -> "Calibration":
        """Load a calibration JSON.

        If "standards" are given they are fitted (order "order", default 3) unless "coefficients"
        are also given, in which case the coefficients are used and the standards only give
        the valid range and the fit statistics.
        """
        with open(path) as fh:
            d = json.load(fh)
        std = d.get("standards") or []
        t = np.array([x["time"] for x in std], float)
        lm = np.log10([x["Mp"] for x in std]) if std else np.array([])
        if d.get("coefficients"):
            c = np.asarray(d["coefficients"], float)
        elif std:
            order = int(d.get("order", 3))
            if len(t) <= order:
                raise ValueError(f"need more than {order} standards for an order-{order} fit")
            c = np.polynomial.polynomial.polyfit(t, lm, order)
        else:
            raise ValueError("calibration needs 'coefficients' or 'standards'")
        r2 = rms = None
        if std:
            pred = np.polynomial.polynomial.polyval(t, c)
            r2 = float(1 - np.sum((lm - pred) ** 2) / np.sum((lm - lm.mean()) ** 2))
            rms = float(np.sqrt(np.mean((10 ** (pred - lm) - 1) ** 2)) * 100)
            rng = (float(t.min()), float(t.max()))
        else:
            rng = tuple(d["valid_range_min"]) if d.get("valid_range_min") else None
        return cls(c, rng, d.get("marker_time"), d.get("name", "calibration"), r2,
                   d.get("flow_rate_mL_min"), len(std), rms, d.get("alignment"))

    def mismatch(self, settings) -> list[str]:
        """Reasons the processing settings put runs on a different time axis than the curve."""
        out = []
        mode = {"marker": "shift"}.get(settings.align, settings.align)
        if mode == "none":
            return out
        if self.marker_time is not None and abs(self.marker_time - settings.marker_target) > 1e-6:
            out.append(f"calibration marker_time {self.marker_time} differs from marker_target "
                       f"{settings.marker_target}: molar masses are offset")
        if self.alignment and self.alignment != mode:
            out.append(f"calibration standards were aligned by '{self.alignment}' but runs are aligned by "
                       f"'{mode}': molar masses are slightly offset")
        return out

    def log_m(self, t):
        return np.polynomial.polynomial.polyval(np.asarray(t, float), self.coefficients)

    def molar_mass(self, t):
        return 10 ** self.log_m(t)

    def averages(self, t, h, limits):
        """Mn, Mw, Mp, dispersity from an RI trace h(t) over integration limits (equal time slices)."""
        sel = (t >= limits[0]) & (t <= limits[1]) & ~np.isnan(h)
        tt, hh = t[sel], np.clip(h[sel], 0, None)
        if self.t_range and (limits[0] < self.t_range[0] or limits[1] > self.t_range[1]):
            warnings.warn(f"integration limits {limits} extend past the standards "
                          f"({self.t_range[0]:.2f}-{self.t_range[1]:.2f} min): extrapolated MW")
        M = self.molar_mass(tt)
        mn = hh.sum() / np.sum(hh / M)
        mw = np.sum(hh * M) / hh.sum()
        mp = float(M[np.argmax(hh)])
        return {"Mn_g_mol": mn, "Mw_g_mol": mw, "Mp_g_mol": mp, "dispersity": mw / mn,
                "mw_limits_min": f"{limits[0]}-{limits[1]}"}
