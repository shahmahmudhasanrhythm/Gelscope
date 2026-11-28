"""Finding bands inside one lane."""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.signal import find_peaks

from .lanes import Lane
from .profiles import clean_profile, noise_level


@dataclass
class Band:
    lane: int
    y: float            # migration distance in pixels from the top of the image
    intensity: float    # peak height (brightness above background)
    area: float         # summed signal under the peak, roughly proportional to DNA amount


def lane_profile(img: np.ndarray, lane: Lane) -> np.ndarray:
    x0, x1 = max(0, lane.x0), min(img.shape[1], lane.x1 + 1)
    return img[:, x0:x1].mean(axis=1)


def detect_bands(
    img: np.ndarray,
    lane: Lane,
    smooth_sigma: float = 1.5,
    rel_prominence: float = 0.05,
    snr: float = 5.0,
    ignore_top: float = 0.07,
    min_distance: int = 4,
) -> list[Band]:
    """A band is a bright horizontal stripe, so it is a peak in the lane's row profile.

    Two filters stop noise from being called a band:
      * relative prominence: at least `rel_prominence` x the strongest band in the lane
      * signal-to-noise: at least `snr` x the estimated noise
    `ignore_top` skips the wells, which glow and would look like a huge band.
    """
    h = img.shape[0]
    raw = lane_profile(img, lane)
    prof = clean_profile(raw, smooth_sigma, baseline_window=max(15, h // 8))
    start = int(ignore_top * h)
    prof[:start] = 0
    if prof.max() <= 0:
        return []
    threshold = max(rel_prominence * prof.max(), snr * noise_level(raw, smooth_sigma))
    peaks, props = find_peaks(prof, prominence=threshold, distance=min_distance, width=1)
    bands = []
    for p, left, right in zip(peaks, props["left_ips"], props["right_ips"]):
        lo, hi = int(np.floor(left)), int(np.ceil(right)) + 1
        bands.append(Band(lane.index, float(p), float(prof[p]), float(prof[lo:hi].sum())))
    return bands
