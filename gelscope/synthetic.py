"""Make fake gel images where we KNOW the right answer.

Real gel photos don't come with an answer key. To test the detector we render
gels ourselves: we choose the band sizes, draw them where physics says they
should migrate, add blur, uneven light and noise, then check whether GelScope
recovers the sizes we chose. (This "synthetic data with known ground truth"
trick is used all over ML research.)
"""
from __future__ import annotations

import numpy as np


def migration_y(bp, top: float, bottom: float, max_bp: float = 20000, min_bp: float = 100) -> np.ndarray:
    """Distance travelled is linear in log10(size): small fragments run further."""
    frac = (np.log10(max_bp) - np.log10(np.asarray(bp, float))) / (np.log10(max_bp) - np.log10(min_bp))
    return top + frac * (bottom - top)


def make_gel(
    lanes: list[list[float]],
    height: int = 420,
    width: int | None = None,
    lane_width: int = 34,
    lane_gap: int = 18,
    band_sigma: float = 2.2,
    noise: float = 0.02,
    smile: float = 0.0,
    dark_bands: bool = False,
    amounts: list[list[float]] | None = None,
    wells: bool = True,
    seed: int = 0,
):
    """Render a gel. `lanes` is a list of band-size lists (bp), one per lane.

    Returns (image uint8, truth) where truth is a list of dicts with each band's
    lane, size and true y position.
    """
    rng = np.random.default_rng(seed)
    n = len(lanes)
    margin = 30
    width = width or margin * 2 + n * lane_width + (n - 1) * lane_gap
    top, bottom = 0.08 * height, 0.92 * height
    yy = np.arange(height)[:, None].astype(float)
    xx = np.arange(width)[None, :].astype(float)

    img = np.zeros((height, width))
    # background glow with an uneven light gradient
    img += 0.08 + 0.05 * (xx / width) + 0.03 * (yy / height)
    truth = []
    for i, sizes in enumerate(lanes):
        x_center = margin + i * (lane_width + lane_gap) + lane_width / 2
        # soft-edged lane mask
        mask = 1 / (1 + np.exp((np.abs(xx - x_center) - lane_width / 2) / 1.5))
        # wells at the top
        if wells:
            img += 0.25 * mask * np.exp(-0.5 * ((yy - 0.04 * height) / 2.0) ** 2)
        for j, bp in enumerate(sizes):
            amt = amounts[i][j] if amounts else 1.0
            # "smile": outer lanes run slightly differently from the middle
            y = float(migration_y(bp, top, bottom)) + smile * ((x_center - width / 2) / (width / 2)) ** 2
            img += 0.6 * amt * mask * np.exp(-0.5 * ((yy - y) / band_sigma) ** 2)
            truth.append({"lane": i, "bp": bp, "y": y})
    img += rng.normal(0, noise, img.shape)
    img = np.clip(img, 0, 1)
    if dark_bands:
        img = 1 - img
    return (img * 255).astype(np.uint8), truth
