"""
Point-and-click version of gpc_tool.

Run on your own computer:   streamlit run app.py
All processing comes from the gpc_tool package, unchanged, so the command line
and this page always give the same result.
"""
import io
import json
import tempfile
import warnings
import zipfile
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
import streamlit as st

from gpc_tool import Calibration, Settings, process_batch, read_run
from gpc_tool import plotting
from gpc_tool.report import build_tables, curves_csv

HERE = Path(__file__).parent
BUILT_IN_CAL = HERE / "peg_calibration_0p4mLmin.json"
LINESTYLES = {"solid": "-", "dashed": "--", "dotted": ":", "dash-dot": "-."}

st.set_page_config(page_title="GPC normalization", layout="wide")


# ----------------------------------------------------------------------------
# helpers
# ----------------------------------------------------------------------------
def workdir():
    """A private scratch folder for this browser tab."""
    if "dir" not in st.session_state:
        st.session_state.dir = tempfile.mkdtemp(prefix="gpc_")
    return Path(st.session_state.dir)


def save_uploads(files):
    d = workdir() / "raw"
    d.mkdir(exist_ok=True)
    paths = []
    for f in files:
        p = d / Path(f.name).name
        p.write_bytes(f.getvalue())
        paths.append(p)
    return paths


FIG_FORMATS = {   # label: (matplotlib format, extension, MIME type, raster?)
    "PNG": ("png", "png", "image/png", True),
    "TIFF (journals)": ("tiff", "tif", "image/tiff", True),
    "SVG (editable)": ("svg", "svg", "image/svg+xml", False),
    "PDF (vector)": ("pdf", "pdf", "application/pdf", False),
}


def fig_bytes(fig, fmt, dpi=300):
    buf = io.BytesIO()
    kw = {"pil_kwargs": {"compression": "tiff_lzw"}} if fmt == "tiff" else {}
    fig.savefig(buf, format=fmt, dpi=dpi, **kw)
    return buf.getvalue()


def figure_download(fig, stem, key, primary=True):
    """Format and resolution pickers plus one download button for a figure."""
    a, b = st.columns(2)
    label = a.selectbox("Format", list(FIG_FORMATS), key=key + "_fmt")
    fmt, ext, mime, raster = FIG_FORMATS[label]
    dpi = b.selectbox("Resolution (dpi)", [300, 600], key=key + "_dpi", disabled=not raster,
                      help="For PNG and TIFF. SVG and PDF are vector and scale to any size.")
    st.download_button(f"Download {'figure' if primary else 'check plots'} ({fmt.upper()})",
                       fig_bytes(fig, fmt, dpi if raster else 300), f"{stem}.{ext}", mime,
                       type="primary" if primary else "secondary", key=key + "_btn")


def pair(label, default, key, lo=0.0, hi=60.0, help=None):
    c1, c2 = st.columns(2)
    a = c1.number_input(f"{label} from", lo, hi, float(default[0]), 0.1, key=key + "a", help=help)
    b = c2.number_input("to", lo, hi, float(default[1]), 0.1, key=key + "b")
    return (min(a, b), max(a, b))


# ----------------------------------------------------------------------------
# sidebar: inputs and settings
# ----------------------------------------------------------------------------
st.title("GPC normalization and overlay")
st.caption("Drop in raw ASTRA dRI exports. Each run is aligned on the solvent system peak, baseline-corrected, "
           "put on a shared time grid and normalized, so runs from different days compare directly.")

d = Settings()
with st.sidebar:
    uploads = st.file_uploader("Raw dRI exports (.csv)", type=["csv", "txt"], accept_multiple_files=True)

    st.subheader("Molar mass")
    cal_choice = st.radio("Calibration", ["Lab PEG/PEO curve (0.4 mL/min)", "Upload a calibration file", "None"],
                          index=0)
    cal_file = None
    if cal_choice.startswith("Upload"):
        cal_file = st.file_uploader("Calibration (.json)", type=["json"])
        st.caption("Same layout as calibration_template.json in the repository.")

    with st.expander("Time alignment"):
        align = st.toggle("Align on the system peak", value=True,
                          help="Moves each run so the negative solvent peak near 35 min sits at the target time.")
        align_mode = st.radio("How", ["scale", "shift"], horizontal=True,
                              help="scale: stretch the time axis by target/peak time (flow-rate correction, "
                                   "matches the lab PEG curve). shift: add a constant offset.")
        marker_window = pair("Look for it", d.marker_window, "mw")
        marker_target = st.number_input("Target time (min)", 0.0, 60.0, d.marker_target, 0.01)
        polarity = st.selectbox("System peak direction", ["negative", "positive"])
    with st.expander("Baseline and normalization"):
        baseline = st.selectbox("Baseline", ["linear", "constant", "none"],
                                help="linear: line through both flat regions; constant: pre-peak region only")
        pre = pair("Flat region before the polymer", d.baseline_pre, "pre")
        post = pair("Flat region after the system peak", d.baseline_post, "post")
        normalize = st.selectbox("Normalize", ["peak", "area", "none"], help="peak: tallest point = 1")
        peak_window = pair("Polymer peak range", d.peak_window, "pk")
        mw_limits = pair("Mn/Mw integration range", d.mw_limits, "mwl")
        smooth = st.number_input("Smoothing width (min, 0 = off)", 0.0, 2.0, 0.0, 0.05)
    with st.expander("Plot"):
        xlim = pair("Time axis", (15.0, 35.0), "x")
        title = st.text_input("Title (optional)")

if not uploads:
    st.info("Add one or more raw exports in the sidebar to start.")
    st.stop()

settings = Settings(align=align_mode if align else "none", marker_window=marker_window,
                    marker_polarity=polarity, marker_target=marker_target,
                    baseline=baseline, baseline_pre=pre, baseline_post=post,
                    normalize=normalize, peak_window=peak_window, mw_limits=mw_limits,
                    smooth_min=smooth)

# ----------------------------------------------------------------------------
# run names, colours and line styles
# ----------------------------------------------------------------------------
paths = save_uploads(uploads)
key = tuple(p.name for p in paths)
if st.session_state.get("names_key") != key:
    st.session_state.names_key = key
    st.session_state.names = pd.DataFrame({
        "show": True,
        "file": [p.name for p in paths],
        "label": [read_run(p).name for p in paths],
        "color": [plotting.PALETTE[i % len(plotting.PALETTE)] for i in range(len(paths))],
        "line": "solid",
    })

st.markdown("**Runs** · edit the legend names, colours (hex) and line styles here.")
names = st.data_editor(
    st.session_state.names, hide_index=True, width="stretch", key="names_editor",
    column_config={
        "show": st.column_config.CheckboxColumn("Show"),
        "file": st.column_config.TextColumn("File", disabled=True),
        "label": st.column_config.TextColumn("Legend name"),
        "color": st.column_config.TextColumn("Colour"),
        "line": st.column_config.SelectboxColumn("Line", options=list(LINESTYLES)),
    })
names = names[names["show"]]
if names.empty:
    st.warning("Tick at least one run.")
    st.stop()
if names["label"].duplicated().any():
    st.error("Two runs have the same legend name. Give each a different name.")
    st.stop()

# ----------------------------------------------------------------------------
# process
# ----------------------------------------------------------------------------
with warnings.catch_warnings(record=True) as caught:
    warnings.simplefilter("always")
    runs = [read_run(workdir() / "raw" / row.file, row.label) for row in names.itertuples()]
    try:
        results = process_batch(runs, settings)
    except Exception as e:  # noqa: BLE001 - show the reason on the page
        st.error(f"Could not process the runs: {e}")
        st.stop()
    cal = None
    try:
        if cal_choice.startswith("Lab"):
            cal = Calibration.from_file(BUILT_IN_CAL)
        elif cal_file is not None:
            p = workdir() / "calibration.json"
            p.write_bytes(cal_file.getvalue())
            cal = Calibration.from_file(p)
    except Exception as e:  # noqa: BLE001
        st.error(f"Could not read the calibration: {e}")
    if cal is not None:
        for msg in cal.mismatch(settings):
            warnings.warn(msg)
    tables = build_tables(results, settings, cal)

colors = dict(zip(names["label"], names["color"]))
styles = {r.label: LINESTYLES.get(r.line, "-") for r in names.itertuples()}
fig = plotting.overlay(results, None, xlim=xlim, colors=colors, styles=styles, title=title or None)
qc_fig = plotting.qc(results, None, settings)

left, right = st.columns([3, 2])
with left:
    st.pyplot(fig, width="stretch")
    fcol, dcol = st.columns(2)
    with fcol:
        st.markdown("**Download the figure**")
        figure_download(fig, "gpc_overlay", "fig")
    with dcol:
        st.markdown("**Download the normalized curves** (JMP, Excel, Origin, Prism)")
        layout = st.radio("Layout", ["Wide: one column per run", "Long: stacked (JMP)"], key="csv_layout",
                          help="Wide: a time column, then one column per run, headed with its legend name "
                               "(Excel, Origin, Prism). Long: Run, Time, Normalized RI, one row per point "
                               "(JMP Graph Builder: Time on X, Normalized RI on Y, Run as Overlay).")
        span = st.radio("Time range", ["Plot range", "Full processed range"], key="csv_range", horizontal=True,
                        help=f"Plot range: {xlim[0]:g}-{xlim[1]:g} min, as on the overlay. "
                             f"Full: {settings.window[0]:g}-{settings.window[1]:g} min.")
        extra = st.checkbox("Add elution volume and PEG-equivalent log M", value=False, disabled=cal is None,
                            key="csv_extra")
        long_layout = layout.startswith("Long")
        curves = curves_csv(results, "long" if long_layout else "wide",
                            tuple(xlim) if span == "Plot range" else None, cal, extra)
        st.download_button("Download curves (CSV)", curves.to_csv(index=False).encode("utf-8-sig"),
                           "gpc_normalized_curves_long.csv" if long_layout else "gpc_normalized_curves.csv",
                           "text/csv", type="primary", key="csv_curves")
        st.caption(f"{len(curves):,} rows x {curves.shape[1]} columns. Every run shares the same aligned time "
                   "points, so rows line up across runs.")

with right:
    summ = tables["summary"]
    show = {"label": "Run", "time_shift_min": "System peak moved (min)", "peak_time_min": "Peak (min)",
            "signal_to_noise": "S/N"}
    if cal is not None:
        summ = summ.assign(Mn_kDa=summ["Mn_g_mol"] / 1e3, Mw_kDa=summ["Mw_g_mol"] / 1e3,
                           Mp_kDa=summ["Mp_g_mol"] / 1e3)
        show.update({"Mn_kDa": "Mn (kDa)", "Mw_kDa": "Mw (kDa)", "Mp_kDa": "Mp (kDa)", "dispersity": "Đ"})
    st.dataframe(summ[list(show)].rename(columns=show).round(3), hide_index=True, width="stretch")
    if cal is not None:
        st.caption(f"Molar masses are PEG-equivalent ({cal.name}"
                   + (f"; R² {cal.r2:.4f}, standards {cal.t_range[0]:.2f}–{cal.t_range[1]:.2f} min" if cal.r2 else "")
                   + f"), integrated {settings.mw_limits[0]:g}–{settings.mw_limits[1]:g} min.")
    for w in caught:
        st.warning(str(w.message))

    # everything in one zip
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr("gpc_overlay.png", fig_bytes(fig, "png"))
        z.writestr("gpc_overlay.svg", fig_bytes(fig, "svg"))
        z.writestr("gpc_qc.png", fig_bytes(qc_fig, "png", 150))
        z.writestr("gpc_summary.csv", tables["summary"].to_csv(index=False))
        z.writestr("gpc_normalized_wide.csv", tables["wide"].to_csv(index=False))
        z.writestr("gpc_normalized_long.csv", tables["long"].to_csv(index=False))
        for name, df in tables["runs"].items():
            z.writestr(f"runs/{name}_clean.csv", df.to_csv(index=False))
        z.writestr("settings_used.json", json.dumps(
            {"processing": settings.to_dict(), "calibration": cal.name if cal else None,
             "runs": names[["file", "label", "color", "line"]].to_dict("records")}, indent=2))
    st.download_button("Download everything (zip)", buf.getvalue(), "gpc_results.zip", "application/zip")

with st.expander("Check each run's baseline and alignment"):
    st.caption("Blue: raw trace after the shift. Orange dashes: fitted baseline. Green bands: flat regions used "
               "for the baseline. Dotted line: target time for the system peak.")
    st.pyplot(qc_fig, width="stretch")
    figure_download(qc_fig, "gpc_check_plots", "qc", primary=False)
plt.close(fig)
plt.close(qc_fig)
