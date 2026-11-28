"""The full pipeline: image → lanes → bands → sizes."""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from .bands import Band, detect_bands
from .calibration import Calibration, fit_ladder, match_ladder
from .image import load_gray, normalize_polarity
from .lanes import Lane, detect_lanes


@dataclass
class GelResult:
    image: np.ndarray
    lanes: list[Lane]
    bands: list[Band]
    ladder_lane: int
    calibration: Calibration | None
    inverted: bool
    warnings: list[str] = field(default_factory=list)

    def table(self) -> pd.DataFrame:
        rows = []
        for b in self.bands:
            row = {
                "lane": b.lane + 1,  # humans count lanes from 1
                "y_px": round(b.y, 1),
                "intensity": round(b.intensity, 4),
                "relative_amount": None,
                "size_bp": None,
                "in_ladder_range": None,
                "is_ladder": b.lane == self.ladder_lane,
            }
            if self.calibration is not None:
                row["size_bp"] = int(round(float(self.calibration.predict_bp(b.y))))
                row["in_ladder_range"] = self.calibration.in_range(b.y)
            rows.append(row)
        df = pd.DataFrame(rows)
        if not df.empty:
            # Brightness relative to the brightest band in the same lane
            area = pd.Series([b.area for b in self.bands])
            df["relative_amount"] = (area / area.groupby(df["lane"]).transform("max")).round(2)
        return df

    def check_expected(self, lane: int, expected_bp: float, tolerance: float = 0.10) -> list[int]:
        """Molecular-cloning helper: does lane `lane` (1-based) have a band within ±tolerance
        of the size you expect (e.g. your insert after a restriction digest)?"""
        df = self.table()
        if df.empty or self.calibration is None:
            return []
        hits = df[(df["lane"] == lane) & ((df["size_bp"] - expected_bp).abs() <= tolerance * expected_bp)]
        return hits["size_bp"].tolist()


def analyze_gel(
    source,
    ladder_sizes: list[int] | None = None,
    ladder_lane: int = 0,
    lanes: list[Lane] | None = None,
    fit_degree: int = 2,
    band_rel_prominence: float = 0.05,
    ignore_top: float = 0.07,
    min_rel_to_gel: float = 0.05,
) -> GelResult:
    """Run everything. `ladder_lane` is 0-based here; the app shows lanes from 1."""
    img, inverted = normalize_polarity(load_gray(source))
    warnings: list[str] = []
    if inverted:
        warnings.append("Image had a light background, so it was inverted (bands are now bright).")

    lanes = lanes if lanes is not None else detect_lanes(img)
    if not lanes:
        return GelResult(img, [], [], ladder_lane, None, inverted, warnings + ["No lanes found."])

    bands: list[Band] = []
    for lane in lanes:
        bands.extend(detect_bands(img, lane, rel_prominence=band_rel_prominence, ignore_top=ignore_top))

    # Second filter across the whole gel. Inside an EMPTY lane, the strongest
    # "peak" is just noise, so a threshold relative to that lane passes noise.
    # Comparing with the brightest band on the whole gel removes it.
    if bands:
        strongest = max(b.intensity for b in bands)
        bands = [b for b in bands if b.intensity >= min_rel_to_gel * strongest]

    calibration = None
    if ladder_sizes:
        if not 0 <= ladder_lane < len(lanes):
            warnings.append(f"Ladder lane {ladder_lane + 1} doesn't exist; found {len(lanes)} lanes.")
        else:
            ladder_ys = [b.y for b in bands if b.lane == ladder_lane]
            ys, sizes, note = match_ladder(ladder_ys, ladder_sizes)
            if note:
                warnings.append(note)
            try:
                calibration = fit_ladder(ys, sizes, degree=fit_degree)
                if calibration.residual_pct > 5:
                    warnings.append(
                        f"Ladder fit is poor (average error {calibration.residual_pct:.1f}%). "
                        "Check the ladder lane and preset."
                    )
            except (ValueError, TypeError) as e:
                warnings.append(f"Could not calibrate: {e}")

    return GelResult(img, lanes, bands, ladder_lane, calibration, inverted, warnings)
