# Learning guide: how GelScope works

You picked "I build, you study", so this is your study plan. Do the sections in order. Each one says which file to read, the idea to understand, and a small exercise. Do the exercises. They're what turn "Claude built it" into "I can explain and extend it."

---

## Week 1: images are just arrays

**Read:** `gelscope/image.py`

- A grayscale image is a 2-D NumPy array: `img[y, x]` is the brightness at row `y`, column `x`.
- `load_gray` rescales brightness to 0–1 using the 0.5th and 99.5th percentiles, so a few hot pixels can't squash everything else.
- `normalize_polarity`: most of a gel is background. If the *median* pixel is bright, the background is bright, so we flip the image to make bands bright on dark.

**Exercise:** open `examples/dark_bands.png`, print `img.shape`, `img.min()`, `img.max()` and `np.median(img)`. Plot a histogram of the pixel values with matplotlib. Can you see the background and the bands as two separate groups?

## Week 2: from 2-D to 1-D (profiles and peaks)

**Read:** `gelscope/profiles.py`, `gelscope/lanes.py`, `gelscope/bands.py`

The main trick in this project: **collapse the image into 1-D curves.**
- Each column's maximum gives a curve with one hump per lane.
- Averaging across one lane gives a curve with one peak per band.

Finding peaks in a 1-D curve is easy with `scipy.signal.find_peaks`. Learn its key arguments:
- `prominence`: how far a peak rises above its surroundings
- `distance`: the minimum gap between peaks

**Background subtraction** (`baseline`): a rolling *minimum* follows the valleys between peaks. Subtracting it removes uneven lighting.

**Noise estimate** (`noise_level`): the *median absolute deviation* (MAD) is a robust way to measure noise. Peaks are rare, so the median ignores them. A band must be several times louder than the noise. This is a **signal-to-noise ratio** (SNR) threshold, the same idea used everywhere from astronomy to ECGs.

**Exercises:**
1. Plot the lane profile for lane 3 of the example gel, before and after `clean_profile`.
2. In `bands.py`, change `snr=5.0` to `2.0` and run `python scripts/benchmark.py`. What happens to precision, and why?

## Week 3: the physics (log-linear migration)

**Read:** `gelscope/calibration.py`

DNA is negatively charged and moves through the agarose mesh towards the + electrode. Big fragments get tangled more, so they move less. Over the useful range, **distance ≈ a − b·log(size)**. That's why ladder photos look evenly spaced on a log scale.

- `fit_ladder` fits `log10(bp)` as a polynomial in distance using `np.polyfit`.
- **R²** measures how well the curve fits the ladder (1.0 = perfect).
- **Extrapolation:** a fit is only trustworthy *between* the ladder bands. Outside them, GelScope adds a "?".
- **Overfitting:** a degree-9 polynomial through 10 points fits them perfectly and is wildly wrong in between. That's why the degree is capped at `n_bands − 2`.

**Exercise:** in the app, switch the ladder fit between 1, 2 and 3. Watch "Ladder error". Then explain in two sentences why 2 is the default.

## Week 4: testing with synthetic data

**Read:** `gelscope/synthetic.py`, `tests/test_pipeline.py`, `scripts/benchmark.py`

Real gel photos don't come with answers. So we **render fake gels where we chose the sizes**, then check whether GelScope recovers them. This idea (synthetic data with known ground truth) is a standard ML research tool.

The benchmark reports:
- **Recall:** what share of the real bands were found
- **Precision:** what share of the found bands are real
- **Size error:** median and 95th-percentile % error

**Exercise:** the "smile" setting makes errors jump from 0.4% to 3%. Read `make_gel` to see how smile is simulated. Then think about how putting a ladder on *both* sides of the gel could correct it. (This is the first item on the Roadmap. Try to build it.)

## Then: make it yours

1. **Real data.** Photograph gels in your lab (ask your TA; don't share anything you shouldn't). For 20 photos, write down the band sizes you'd read by eye. Run GelScope on them and compute the same metrics as the benchmark. Put the real-photo numbers in the README next to the synthetic ones. That table is what makes this project credible.
2. **A small CNN.** Once you've done Andrew Ng's course, train a tiny convolutional network to predict band positions, on synthetic gels plus your real ones. Compare it with this classical pipeline. Either result is worth writing up.
3. **Deploy.** Put the Streamlit app on Streamlit Community Cloud and add the link to the README and your CV.

## Questions you should be able to answer in an interview

- Why do you take the log of the fragment size?
- How do you tell a faint band from noise?
- What is the difference between precision and recall, and which one dropped in the noisiest setting?
- Why can't automatic detection see an empty lane with no well, and what did you do about it?
- Your synthetic results look great. Why might real photos be worse?
