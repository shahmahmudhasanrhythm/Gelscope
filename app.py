"""GelScope web app.   Run:  streamlit run app.py"""
import io

import streamlit as st

from gelscope import LADDERS, analyze_gel
from gelscope.image import load_gray, normalize_polarity
from gelscope.lanes import detect_lanes, evenly_spaced_lanes
from gelscope.plot import annotate

st.set_page_config(page_title="GelScope", page_icon="🧬", layout="wide")
st.title("🧬 GelScope")
st.caption("Upload an agarose gel photo. GelScope finds lanes and bands and estimates fragment sizes from your ladder.")

with st.sidebar:
    st.header("Settings")
    preset = st.selectbox("Ladder", list(LADDERS) + ["Custom"])
    if preset == "Custom":
        text = st.text_input("Ladder sizes in bp, largest first", "10000, 8000, 6000, 5000, 4000, 3000, 2000, 1500, 1000, 500")
        ladder = [int(x) for x in text.replace(" ", "").split(",") if x]
    else:
        ladder = LADDERS[preset]
        st.caption("Check these sizes against your ladder's datasheet: " + ", ".join(f"{x:,}" for x in ladder))
    ladder_lane = st.number_input("Ladder is in lane", min_value=1, value=1, step=1)
    st.divider()
    st.subheader("Check a cloning result")
    expected_bp = st.number_input("Expected band (bp), 0 = off", min_value=0, value=0, step=50)
    expected_lane = st.number_input("…in lane", min_value=1, value=2, step=1)
    st.divider()
    with st.expander("Advanced"):
        sensitivity = st.slider("Band sensitivity", 0.01, 0.30, 0.05, help="Lower finds fainter bands, but also more noise.")
        ignore_top = st.slider("Ignore top of image (wells)", 0.0, 0.25, 0.07)
        degree = st.radio("Ladder fit", [1, 2, 3], index=1, horizontal=True, help="1 = straight line on log scale (textbook). 2 usually fits real gels better.")
        manual = st.checkbox("Set lanes manually (if a lane is empty or missed)")

uploaded = st.file_uploader("Gel image (PNG, JPG, TIFF)", type=["png", "jpg", "jpeg", "tif", "tiff"])
use_example = st.button("…or try an example gel")

source = None
if uploaded is not None:
    source = io.BytesIO(uploaded.getvalue())
elif use_example or st.session_state.get("example"):
    st.session_state["example"] = True
    source = "examples/cloning_check.png"

if source is None:
    st.info("Upload a gel photo to start. Tip: crop it so only the gel is in the frame.")
    st.stop()

lanes = None
if manual:
    img, _ = normalize_polarity(load_gray(source))
    if hasattr(source, "seek"):
        source.seek(0)
    auto = detect_lanes(img)
    w = img.shape[1]
    c1, c2, c3 = st.columns(3)
    n = c1.number_input("Number of lanes", 1, 30, max(len(auto), 1))
    x_start = c2.slider("First lane centre (px)", 0, w, int(auto[0].center) if auto else w // 10)
    x_end = c3.slider("Last lane centre (px)", 0, w, int(auto[-1].center) if auto else 9 * w // 10)
    lanes = evenly_spaced_lanes(int(n), x_start, x_end)

result = analyze_gel(source, ladder_sizes=ladder, ladder_lane=int(ladder_lane) - 1, lanes=lanes,
                     fit_degree=degree, band_rel_prominence=sensitivity, ignore_top=ignore_top)

for w in result.warnings:
    st.warning(w)

left, right = st.columns([3, 2])
with left:
    fig = annotate(result, expected_bp=expected_bp or None, expected_lane=int(expected_lane))
    st.pyplot(fig, use_container_width=True)
with right:
    if result.calibration:
        c = result.calibration
        m1, m2, m3 = st.columns(3)
        m1.metric("Lanes", len(result.lanes))
        m2.metric("Ladder fit R²", f"{c.r2:.4f}")
        m3.metric("Ladder error", f"{c.residual_pct:.1f}%")
    if expected_bp:
        hits = result.check_expected(int(expected_lane), expected_bp)
        if hits:
            st.success(f"✅ Lane {expected_lane} has a band at {hits[0]:,} bp, within 10% of {expected_bp:,} bp.")
        else:
            st.error(f"❌ No band within 10% of {expected_bp:,} bp in lane {expected_lane}.")
    table = result.table()
    st.dataframe(table[~table["is_ladder"]].drop(columns=["is_ladder"]), hide_index=True, use_container_width=True)
    st.download_button("Download all bands (CSV)", table.to_csv(index=False), "gelscope_bands.csv", "text/csv")

st.caption("Sizes are estimates (typically within a few % on a straight, well-resolved gel). "
           "'?' marks bands outside the ladder range. Don't use this alone for decisions that matter.")
