"""Create example gel images in examples/ (run from the repo root)."""
import sys
from pathlib import Path

from PIL import Image

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from gelscope import LADDERS  # noqa: E402
from gelscope.synthetic import make_gel  # noqa: E402

out = Path(__file__).resolve().parents[1] / "examples"
out.mkdir(exist_ok=True)
ladder = LADDERS["NEB 1 kb"]

# A typical cloning check: ladder, uncut plasmid-ish band, a digest releasing an insert, colony PCR products
img, _ = make_gel([ladder, [5400], [4200, 1200], [4200, 1200], [1200], [], [1200]], noise=0.03, smile=3, seed=11)
Image.fromarray(img).save(out / "cloning_check.png")

img, _ = make_gel([[3000, 800], ladder, [6500, 2500, 750]], noise=0.04, dark_bands=True, seed=12)
Image.fromarray(img).save(out / "dark_bands.png")
print("wrote", *sorted(p.name for p in out.glob("*.png")))
