"""Measure GelScope on N random synthetic gels with known answers.

    python scripts/benchmark.py --n 200

Reports band recall (true bands found), precision (found bands that are real)
and size error. Harder settings (noise, smile) show where it breaks.
Real gels are harder than these, so treat the numbers as an upper bound
until you test on labelled photos from your own lab.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from gelscope import LADDERS, analyze_gel  # noqa: E402
from gelscope.synthetic import make_gel, migration_y  # noqa: E402


def random_lane(rng) -> list[float]:
    k = rng.integers(0, 4)  # 0-3 bands
    sizes = []
    while len(sizes) < k:
        s = float(np.round(10 ** rng.uniform(np.log10(600), np.log10(9000)), -1))
        # real gels can't resolve bands that are too close; keep them >= 12 px apart here
        if all(abs(migration_y(s, 34, 386) - migration_y(t, 34, 386)) > 12 for t in sizes):
            sizes.append(s)
    return sizes


def run(n: int, noise: float, smile: float, seed: int = 0):
    rng = np.random.default_rng(seed)
    ladder = LADDERS["NEB 1 kb"]
    tp = fp = fn = 0
    errors = []
    for g in range(n):
        samples = [random_lane(rng) for _ in range(rng.integers(2, 7))]
        img, truth = make_gel([ladder] + samples, noise=noise, smile=smile,
                              dark_bands=bool(rng.integers(0, 2)), seed=int(rng.integers(1e9)))
        r = analyze_gel(img, ladder, ladder_lane=0)
        if len(r.lanes) != len(samples) + 1 or r.calibration is None:
            fn += sum(len(s) for s in samples)
            continue
        table = r.table()
        for i, sizes in enumerate(samples, start=2):
            found = sorted(table.query("lane == @i")["size_bp"].tolist())
            unmatched = list(found)
            for s in sizes:
                best = min(unmatched, key=lambda f: abs(f - s), default=None)
                if best is not None and abs(best - s) / s <= 0.15:
                    tp += 1
                    errors.append(abs(best - s) / s * 100)
                    unmatched.remove(best)
                else:
                    fn += 1
            fp += len(unmatched)
    recall = tp / max(tp + fn, 1)
    precision = tp / max(tp + fp, 1)
    med = float(np.median(errors)) if errors else float("nan")
    p95 = float(np.percentile(errors, 95)) if errors else float("nan")
    return recall, precision, med, p95


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=100)
    args = ap.parse_args()
    print(f"{'setting':<28}{'recall':>8}{'precision':>11}{'median err':>12}{'95th pct err':>14}")
    for name, noise, smile in [("clean", 0.01, 0), ("noisy", 0.05, 0), ("noisy + smile 6px", 0.05, 6), ("very noisy + smile 12px", 0.08, 12)]:
        rec, prec, med, p95 = run(args.n, noise, smile)
        print(f"{name:<28}{rec:>8.0%}{prec:>11.0%}{med:>11.1f}%{p95:>13.1f}%")
