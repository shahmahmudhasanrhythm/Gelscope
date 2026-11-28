"""Draw the results on top of the gel."""
from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from .analyze import GelResult


def annotate(result: GelResult, expected_bp: float | None = None, expected_lane: int | None = None):
    h, w = result.image.shape
    fig, ax = plt.subplots(figsize=(min(14, 2 + w / 60), min(10, 1.5 + h / 60)), dpi=110)
    ax.imshow(result.image, cmap="gray", aspect="auto")
    table = result.table()
    for lane in result.lanes:
        color = "#f2b134" if lane.index == result.ladder_lane else "#4cc9f0"
        ax.axvspan(lane.x0, lane.x1, color=color, alpha=0.08)
        label = "L" if lane.index == result.ladder_lane else str(lane.index + 1)
        ax.text(lane.center, 4, label, color=color, ha="center", va="top", fontsize=9, weight="bold")
    for _, r in table.iterrows():
        lane = result.lanes[int(r["lane"]) - 1]
        hit = (
            expected_bp is not None and r["lane"] == expected_lane and r["size_bp"] is not None
            and abs(r["size_bp"] - expected_bp) <= 0.1 * expected_bp
        )
        color = "#2ec4b6" if hit else ("#f2b134" if r["is_ladder"] else "#ff4d6d")
        ax.plot([lane.x0, lane.x1], [r["y_px"]] * 2, color=color, lw=1.2)
        if r["size_bp"] is not None:
            txt = f"{r['size_bp']:,}" + ("" if r["in_ladder_range"] else "?")
            ax.text(lane.x1 + 2, r["y_px"], txt, color=color, fontsize=7, va="center",
                    bbox=dict(facecolor="black", alpha=0.65, pad=0.8, linewidth=0))
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_title("GelScope: L = ladder, ? = outside ladder range (extrapolated)", fontsize=9)
    fig.tight_layout()
    return fig
