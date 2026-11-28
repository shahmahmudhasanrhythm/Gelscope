"""Finding the vertical lanes."""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.ndimage import gaussian_filter
from scipy.signal import find_peaks

from .profiles import clean_profile


@dataclass
class Lane:
    index: int
    center: float
    half_width: float

    @property
    def x0(self) -> int:
        return int(round(self.center - self.half_width))

    @property
    def x1(self) -> int:
        return int(round(self.center + self.half_width))


def detect_lanes(img: np.ndarray, min_separation: int | None = None, rel_prominence: float = 0.15) -> list[Lane]:
    """Every lane has something bright in it (bands, or at least the well), so
    for each column we take its BRIGHTEST point. Lanes become humps in that
    column profile and find_peaks returns the hump centres.

    Why the maximum and not the average? A lane with one faint band has a low
    average but a clear maximum. Using the average, lanes with few bands
    disappeared next to the busy ladder lane.
    """
    h, w = img.shape
    smoothed = gaussian_filter(img, sigma=(2.0, 1.0))  # blur so single noisy pixels can't win
    col_profile = smoothed.max(axis=0)
    min_sep = min_separation or max(8, w // 40)
    prof = clean_profile(col_profile, smooth_sigma=min_sep / 4, baseline_window=w // 3)
    if prof.max() <= 0:
        return []
    peaks, _ = find_peaks(prof, distance=min_sep, prominence=rel_prominence * prof.max())
    if len(peaks) == 0:
        return []
    spacing = float(np.median(np.diff(peaks))) if len(peaks) > 1 else w / 4
    half = 0.3 * spacing  # use the middle of each lane, away from neighbours
    return [Lane(i, float(p), half) for i, p in enumerate(peaks)]


def evenly_spaced_lanes(n: int, x_start: float, x_end: float) -> list[Lane]:
    """Manual fallback: the user says how many lanes there are and where they span.
    Useful when a lane is empty (no DNA), which automatic detection can't see."""
    if n < 1:
        return []
    if n == 1:
        return [Lane(0, (x_start + x_end) / 2, (x_end - x_start) / 2 * 0.7)]
    centers = np.linspace(x_start, x_end, n)
    half = 0.35 * (centers[1] - centers[0])
    return [Lane(i, float(c), half) for i, c in enumerate(centers)]
