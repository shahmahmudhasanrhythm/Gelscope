"""Loading a gel photo and turning it into a clean 2-D intensity array."""
from __future__ import annotations

import numpy as np
from PIL import Image


def load_gray(source) -> np.ndarray:
    """Read an image (path, file object or array) as float32 grayscale in [0, 1]."""
    if isinstance(source, np.ndarray):
        arr = source.astype(np.float32)
        if arr.ndim == 3:
            arr = arr[..., :3].mean(axis=2)
    else:
        arr = np.asarray(Image.open(source).convert("L"), dtype=np.float32)
    lo, hi = np.percentile(arr, [0.5, 99.5])
    if hi <= lo:
        return np.zeros_like(arr)
    return np.clip((arr - lo) / (hi - lo), 0.0, 1.0)


def normalize_polarity(img: np.ndarray) -> tuple[np.ndarray, bool]:
    """Make DNA bright on a dark background.

    UV / blue-light photos already look like that (glowing bands). Scanned or
    stained-and-photographed gels are often the opposite: dark bands on a light
    background. Most of a gel is background, so if the median pixel is bright,
    the background is bright and we flip the image.
    """
    inverted = float(np.median(img)) > 0.5
    return (1.0 - img if inverted else img), inverted
