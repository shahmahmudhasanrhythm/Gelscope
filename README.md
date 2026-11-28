# 🧬 GelScope

**Upload a photo of an agarose gel. GelScope finds the lanes and bands and estimates every fragment's size in base pairs from your DNA ladder.** It can also check whether a cloning experiment worked: "is there a ~1,200 bp band in lane 3?"

I built it after running digests and colony PCRs in my molecular cloning lab and reading band sizes off the ladder by eye.

![Annotated example](docs/example_annotated.png)

*Lane 3 (green) has a band within 10% of the expected 1,200 bp insert. "?" marks bands outside the ladder's range.*

## How it works

```
photo ──► grayscale + auto-invert ──► lanes ──► bands ──► ladder fit ──► sizes
```

1. **Lanes:** take each column's brightest point. Lanes (bands and wells) show up as humps; `scipy.signal.find_peaks` finds them.
2. **Bands:** average each lane into a 1-D brightness profile, subtract the background (rolling minimum), and find peaks that clear both a noise-based threshold and a gel-wide brightness threshold.
3. **Calibration:** migration distance is roughly linear in **log(size)**. GelScope fits `log10(bp) = f(distance)` on the ladder bands (quadratic by default) and reads off every other band's size.
4. **Checks:** a poor ladder fit, the wrong number of ladder bands, and bands outside the ladder range are all flagged rather than hidden.

## Accuracy

Measured on synthetic gels where the true sizes are known (`python scripts/benchmark.py --n 100`):

| Setting | Band recall | Precision | Median size error | 95th percentile error |
|---|---|---|---|---|
| Clean | 100% | 100% | 0.4% | 0.9% |
| Noisy | 100% | 98% | 0.4% | 0.9% |
| Noisy + 6 px "smile" | 100% | 98% | 3.2% | 5.2% |
| Very noisy + 12 px smile | 100% | 81% | 6.5% | 10.6% |

Real photos are harder than synthetic ones: glare, tilt, smears, saturated bands. **The next step is labelling real gels** (see Roadmap).

## Run it

```bash
pip install -r requirements.txt
streamlit run app.py          # then click "try an example gel"
```

As a library:

```python
from gelscope import analyze_gel, LADDERS
result = analyze_gel("my_gel.jpg", ladder_sizes=LADDERS["NEB 1 kb"], ladder_lane=0)
print(result.table())
print(result.check_expected(lane=3, expected_bp=1200))
```

## Tests

```bash
pip install -r requirements-dev.txt
pytest                      # 10 tests on synthetic gels: noise, inverted images, faint bands, empty lanes
```

## Project structure

```
gelscope/
  image.py        load, normalise, auto-invert
  profiles.py     1-D signal tools: background removal, noise estimate
  lanes.py        lane detection (+ manual fallback)
  bands.py        band detection inside a lane
  calibration.py  ladder matching and the log-size fit
  analyze.py      the full pipeline → GelResult
  synthetic.py    renders fake gels with known answers (for tests and benchmarks)
  plot.py         annotated figure
  ladders.py      ladder presets (check against your datasheet!)
app.py            Streamlit UI
scripts/          benchmark + example generator
tests/
```

## Roadmap

- [ ] Collect 20+ real gel photos from lab sessions (ask your TA first) and label band sizes by hand
- [ ] Report accuracy on real photos next to the synthetic numbers
- [ ] Correct for "smiling" using ladders on both sides of the gel
- [ ] Detect tilted gels and rotate them automatically
- [ ] Train a small CNN for lane and band detection on synthetic + real data, and compare it with the classical pipeline

## Limitations

Estimates are only as good as the ladder and the photo. Overloaded (saturated) bands, smears, and bands closer than the gel can resolve will give wrong sizes. Don't use this as the only check for anything that matters.
