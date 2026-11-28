"""Turning migration distance into base pairs using the ladder.

THE KEY IDEA: in an agarose gel, a DNA fragment's migration distance is roughly
proportional to the LOGARITHM of its size. Doubling the size moves the band up by
about the same distance whether you go from 500 to 1000 bp or from 4000 to 8000 bp.
So we fit  log10(size) = f(distance)  on the ladder bands, whose sizes we know,
and use f to read off the size of every other band.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass
class Calibration:
    coeffs: np.ndarray       # polynomial coefficients for log10(bp) as a function of y
    y_min: float             # ladder range in pixels, for flagging extrapolation
    y_max: float
    r2: float                # goodness of fit on the ladder itself (1.0 = perfect)
    residual_pct: float      # mean |error| in % when predicting the ladder's own sizes

    def predict_bp(self, y) -> np.ndarray:
        return 10 ** np.polyval(self.coeffs, np.asarray(y, dtype=float))

    def in_range(self, y: float, margin: float = 2.0) -> bool:
        return self.y_min - margin <= y <= self.y_max + margin


def fit_ladder(ys: list[float], sizes_bp: list[float], degree: int = 2) -> Calibration:
    """Fit log10(size) against distance.

    A straight line (degree 1) is the textbook relationship, but real gels bend
    at the very large and very small ends, so a gentle quadratic usually fits
    better. We never go higher than (number of bands - 2) to avoid overfitting.
    """
    ys = np.asarray(ys, dtype=float)
    sizes = np.asarray(sizes_bp, dtype=float)
    if len(ys) != len(sizes):
        raise ValueError(f"{len(ys)} ladder bands detected but {len(sizes)} sizes given")
    if len(ys) < 3:
        raise ValueError("Need at least 3 ladder bands to calibrate")
    order = np.argsort(ys)
    ys, sizes = ys[order], np.sort(sizes)[::-1]  # top band (smallest y) = largest size
    degree = int(min(degree, len(ys) - 2))
    logs = np.log10(sizes)
    coeffs = np.polyfit(ys, logs, degree)
    pred = np.polyval(coeffs, ys)
    ss_res = float(((logs - pred) ** 2).sum())
    ss_tot = float(((logs - logs.mean()) ** 2).sum())
    r2 = 1 - ss_res / ss_tot if ss_tot > 0 else 1.0
    residual_pct = float(np.mean(np.abs(10 ** pred - sizes) / sizes) * 100)
    return Calibration(coeffs, float(ys.min()), float(ys.max()), r2, residual_pct)


def match_ladder(band_ys: list[float], sizes_bp: list[float]) -> tuple[list[float], list[float], str | None]:
    """Pair detected ladder bands with known sizes.

    If the counts match, pair them in order. If more bands were detected than
    expected, keep the strongest pattern by dropping the extra bands at the
    ends (often the well or a smear). If fewer, we can't know which band is
    missing, so we report it and ask the user to check.
    """
    ys = sorted(band_ys)
    n, m = len(ys), len(sizes_bp)
    if n == m:
        return ys, list(sizes_bp), None
    if n > m:
        best, best_err = None, np.inf
        for start in range(n - m + 1):
            sub = ys[start:start + m]
            try:
                err = fit_ladder(sub, sizes_bp).residual_pct
            except ValueError:
                continue
            if err < best_err:
                best, best_err = sub, err
        return best, list(sizes_bp), f"Found {n} ladder bands but expected {m}; ignored {n - m} extra."
    return ys, list(sizes_bp)[:n], (
        f"Found only {n} ladder bands but expected {m}. Sizes were matched from the top, which "
        "will be wrong if a band in the middle is missing. Check the ladder lane."
    )
