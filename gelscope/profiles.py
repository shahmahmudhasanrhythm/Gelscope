"""1-D signal tools: the heart of lane and band detection.

Idea: instead of analysing millions of pixels, collapse the image into 1-D
"profiles" (average brightness per column, or per row inside a lane). Lanes and
bands then become *peaks* in those curves, and finding peaks is a solved problem.
"""
from __future__ import annotations

import numpy as np
from scipy.ndimage import gaussian_filter1d, minimum_filter1d, uniform_filter1d


def baseline(profile: np.ndarray, window: int) -> np.ndarray:
    """Estimate the slowly-varying background under a profile.

    A rolling minimum follows the valleys between peaks; smoothing it removes
    the staircase effect. Subtracting this removes uneven lighting and the
    background glow of the gel.
    """
    window = max(3, int(window) | 1)  # odd, at least 3
    floor = minimum_filter1d(profile, size=window, mode="nearest")
    return uniform_filter1d(floor, size=window, mode="nearest")


def clean_profile(profile: np.ndarray, smooth_sigma: float, baseline_window: int) -> np.ndarray:
    smoothed = gaussian_filter1d(profile.astype(np.float64), smooth_sigma) if smooth_sigma > 0 else profile
    out = smoothed - baseline(smoothed, baseline_window)
    return np.clip(out, 0, None)


def noise_level(raw_profile: np.ndarray, smooth_sigma: float) -> float:
    """Robust estimate of the noise left in a profile after smoothing it.

    1. Subtract a smoothed copy from the raw profile: what's left is mostly noise.
    2. Take the median absolute deviation (MAD). Bands are rare and narrow,
       so the median ignores them and only "sees" noise.
    3. Gaussian smoothing with width s shrinks white noise by about
       1 / sqrt(2 * sqrt(pi) * s), so scale the estimate down by that.
    """
    raw = raw_profile.astype(np.float64)
    resid = raw - gaussian_filter1d(raw, 3.0)
    mad = float(np.median(np.abs(resid - np.median(resid))))
    sigma_raw = 1.4826 * mad
    shrink = 1.0 / np.sqrt(2 * np.sqrt(np.pi) * smooth_sigma) if smooth_sigma > 0 else 1.0
    return sigma_raw * shrink
