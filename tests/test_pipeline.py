import numpy as np
import pytest

from gelscope import LADDERS, analyze_gel
from gelscope.calibration import fit_ladder, match_ladder
from gelscope.lanes import evenly_spaced_lanes
from gelscope.synthetic import make_gel

LADDER = LADDERS["NEB 1 kb"]


def sizes_found(result, lane):
    return sorted(result.table().query("lane == @lane")["size_bp"].tolist())


def assert_close(found, expected, tol=0.08):
    assert len(found) == len(expected), f"found {found}, expected {expected}"
    for f, e in zip(sorted(found), sorted(expected)):
        assert abs(f - e) / e <= tol, f"{f} vs {e}"


def test_clean_gel_recovers_sizes():
    samples = [[3000], [1200, 4500], [750, 2500, 6500]]
    img, _ = make_gel([LADDER] + samples, seed=1)
    r = analyze_gel(img, LADDER, ladder_lane=0)
    assert len(r.lanes) == 4
    assert r.calibration.r2 > 0.999
    for i, s in enumerate(samples, start=2):
        assert_close(sizes_found(r, i), s)


def test_noisy_dark_band_gel():
    """Inverted image (dark bands on light background) plus heavy noise."""
    img, _ = make_gel([LADDER, [1500, 5000]], noise=0.05, dark_bands=True, seed=2)
    r = analyze_gel(img, LADDER, ladder_lane=0)
    assert r.inverted
    assert_close(sizes_found(r, 2), [1500, 5000])


def test_faint_band_is_still_found():
    img, _ = make_gel([LADDER, [2000, 800]], amounts=[[1] * len(LADDER), [1.0, 0.25]], seed=3)
    r = analyze_gel(img, LADDER, ladder_lane=0)
    assert_close(sizes_found(r, 2), [800, 2000])


def test_ladder_in_last_lane():
    img, _ = make_gel([[2500], [900], LADDER], seed=4)
    r = analyze_gel(img, LADDER, ladder_lane=2)
    assert_close(sizes_found(r, 1), [2500])
    assert_close(sizes_found(r, 2), [900])


def test_expected_insert_check():
    img, _ = make_gel([LADDER, [3000, 1100]], seed=5)
    r = analyze_gel(img, LADDER, ladder_lane=0)
    assert r.check_expected(lane=2, expected_bp=1100)
    assert not r.check_expected(lane=2, expected_bp=1800)


def test_empty_lane_found_from_its_well():
    img, _ = make_gel([LADDER, [], [2000]], seed=6)
    r = analyze_gel(img, LADDER, ladder_lane=0)
    assert len(r.lanes) == 3
    assert sizes_found(r, 2) == []


def test_empty_lane_without_wells_needs_manual_lanes():
    img, _ = make_gel([LADDER, [], [2000]], wells=False, seed=6)
    auto = analyze_gel(img, LADDER, ladder_lane=0)
    assert len(auto.lanes) == 2  # no well, no DNA: nothing to see
    lanes = evenly_spaced_lanes(3, auto.lanes[0].center, auto.lanes[-1].center)
    manual = analyze_gel(img, LADDER, ladder_lane=0, lanes=lanes)
    assert sizes_found(manual, 2) == []
    assert_close(sizes_found(manual, 3), [2000])


def test_fit_ladder_rejects_bad_input():
    with pytest.raises(ValueError):
        fit_ladder([10, 20], [1000, 500])
    with pytest.raises(ValueError):
        fit_ladder([10, 20, 30], [1000, 500])


def test_match_ladder_drops_extra_band():
    true_y = list(np.linspace(50, 300, len(LADDER)))
    ys, sizes, note = match_ladder(true_y + [395.0], LADDER)  # an extra smear at the bottom
    assert note and len(ys) == len(LADDER)
    assert max(ys) < 395


def test_flags_extrapolation():
    img, _ = make_gel([LADDER, [15000]], seed=7)
    r = analyze_gel(img, LADDER, ladder_lane=0)
    row = r.table().query("lane == 2").iloc[0]
    assert not row["in_ladder_range"]
