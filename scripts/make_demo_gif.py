"""Build docs/demo.gif: the pipeline step by step on the example gel."""
import io
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from gelscope import LADDERS, analyze_gel  # noqa: E402

r = analyze_gel(ROOT / "examples" / "cloning_check.png", LADDERS["NEB 1 kb"], ladder_lane=0)
table = r.table()
EXPECTED, EXP_LANE = 1200, 3
STEPS = ["1 · Upload a gel photo", "2 · Find the lanes", "3 · Find the bands",
         "4 · Read sizes off the ladder", "5 · Check the cloning result"]


def frame(step):
    fig, ax = plt.subplots(figsize=(6.4, 4.6), dpi=100)
    fig.patch.set_facecolor("#0b1020")
    ax.imshow(r.image, cmap="gray", aspect="auto")
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values():
        s.set_color("#334155")
    if step >= 1:
        for lane in r.lanes:
            c = "#f2b134" if lane.index == r.ladder_lane else "#5eead4"
            ax.axvspan(lane.x0, lane.x1, color=c, alpha=0.12)
            ax.text(lane.center, 6, "L" if lane.index == r.ladder_lane else str(lane.index + 1),
                    color=c, ha="center", va="top", fontsize=10, weight="bold")
    if step >= 2:
        for _, b in table.iterrows():
            lane = r.lanes[int(b["lane"]) - 1]
            hit = step >= 4 and b["lane"] == EXP_LANE and abs(b["size_bp"] - EXPECTED) <= 0.1 * EXPECTED
            c = "#2ec4b6" if hit else ("#f2b134" if b["is_ladder"] else "#ff4d6d")
            ax.plot([lane.x0, lane.x1], [b["y_px"]] * 2, color=c, lw=2 if hit else 1.3)
            if step >= 3 and not b["is_ladder"]:
                ax.text(lane.x1 + 1, b["y_px"], f"{b['size_bp']:,}", color=c, fontsize=7, va="center",
                        bbox=dict(facecolor="black", alpha=0.7, pad=0.6, linewidth=0))
    title = STEPS[step]
    if step == 4:
        title += f": lane {EXP_LANE} has the {EXPECTED:,} bp insert ✓"
    fig.suptitle(title, color="#f8fafc", fontsize=12, weight="bold", x=0.02, ha="left", y=0.97)
    fig.subplots_adjust(left=0.02, right=0.98, bottom=0.02, top=0.9)
    buf = io.BytesIO()
    fig.savefig(buf, format="png", facecolor=fig.get_facecolor())
    plt.close(fig)
    return Image.open(buf).convert("P", palette=Image.ADAPTIVE, colors=128)


frames = [frame(i) for i in range(len(STEPS))]
(ROOT / "docs").mkdir(exist_ok=True)
frames[0].save(ROOT / "docs" / "demo.gif", save_all=True, append_images=frames[1:],
               duration=[1300, 1300, 1300, 1600, 2600], loop=0, optimize=True)
print("wrote docs/demo.gif")
