"""LEEPO graphical interface (Streamlit).  Start it with ``leepo gui``."""

from __future__ import annotations

import io
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st
from plotly.subplots import make_subplots

try:
    import leepo  # noqa: F401
except ImportError:  # running from a source checkout without installing
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from leepo import __version__, analysis as an, data  # noqa: E402
from leepo import distributions as dist  # noqa: E402
from leepo import library as lib  # noqa: E402
from leepo.geometry import SIZE_DEFINITIONS  # noqa: E402
from leepo.model import (DEFECT_WEIGHTINGS, EE_BASES, Formulation, mg_per_ml_to_mM,  # noqa: E402
                         monodisperse, packing_limit, payload, predict, published_model)

BLUE, ORANGE, AQUA, GREY = "#257de0", "#f47230", "#00b894", "#9aa0a6"
SEQUENTIAL = ["#cce3fd", "#84b9f3", "#338ced", "#1b64be", "#0e3d7e"]

PRESETS = {
    "Xu 2012 worked example (Fig. 2)": Formulation(),
    "Xu 2012 spreadsheet example": Formulation(mean_size=190, size_sd=38, bilayer_thickness=5.2,
                                               lipid_area=0.45, lipid_conc=140, volume=5),
    "Tenofovir in HEPES, 120 mM (Table 3)": Formulation(mean_size=169.4, size_sd=15.9,
                                                        lipid_area=0.3976, lipid_conc=120, volume=3),
    "Large REV vesicles, 450 nm (Table 4)": Formulation(mean_size=450, size_sd=90, lipid_area=0.40,
                                                        bilayer_thickness=4.8, lipid_conc=66, volume=1),
}
WEIGHTING_LABELS = {
    "number": "Number (NTA, cryo-EM counts, DLS number distribution)",
    "volume": "Volume / mass (DLS volume distribution)",
    "intensity": "Intensity (DLS intensity distribution, Z-average)",
    "custom": "Custom diameter exponent",
}
SHAPE_LABELS = {"sphere": "Sphere", "prolate": "Prolate ellipsoid (rugby ball)",
                "oblate": "Oblate ellipsoid (disc)"}

st.set_page_config(page_title="LEEPO - liposome encapsulation", page_icon="🧪", layout="wide")

INK, MUTED, PAGE, PANEL, RULE = "#17212e", "#5b6776", "#eef1f5", "#ffffff", "#d7dde5"
STYLE = f"""
<style>
.stApp, [data-testid="stAppViewContainer"] {{ background: {PAGE}; color: {INK}; }}
[data-testid="stHeader"] {{ background: transparent; }}
[data-testid="stMainBlockContainer"] {{ padding: 1.1rem 1.6rem 2rem; max-width: 1480px; }}
[data-testid="stMainBlockContainer"] [data-testid="stVerticalBlock"] {{ gap: 0.65rem; }}

[data-testid="stSidebar"] {{ background: {PANEL}; border-right: 1px solid {RULE}; }}
[data-testid="stSidebarHeader"] {{ padding: 0.2rem 0.6rem 0; height: 1.6rem; min-height: 0; }}
[data-testid="stSidebarUserContent"] {{ padding: 0 1rem 1.5rem; }}
[data-testid="stSidebar"] [data-testid="stVerticalBlock"] {{ gap: 0.45rem; }}
[data-testid="stSidebar"] [data-testid="stExpander"] details {{ background: #f7f9fb; }}
[data-testid="stSidebar"] [data-testid="stWidgetLabel"] p {{ font-size: 0.82rem; color: {MUTED}; }}
[data-testid="stSidebar"] [data-testid="stNumberInputStepDown"],
[data-testid="stSidebar"] [data-testid="stNumberInputStepUp"] {{ display: none; }}
[data-testid="stSidebar"] [data-testid="stNumberInputContainer"] input {{ padding: 0.3rem 0.6rem; min-height: 2.1rem;
    font-variant-numeric: tabular-nums; }}
[data-testid="stSidebar"] [data-testid="stExpander"] summary {{ padding: 0.3rem 0.6rem; }}
[data-testid="stSidebar"] [data-testid="stExpanderDetails"] {{ padding: 0.5rem 0.7rem 0.7rem; }}

h1, h2, h3 {{ color: {INK}; letter-spacing: -0.01em; }}
[data-testid="stMainBlockContainer"] h3 {{ font-size: 1.02rem; font-weight: 650; line-height: 1.3;
    padding: 0.5rem 0 0.3rem; }}
[data-testid="stCaptionContainer"] {{ color: {MUTED}; }}
[data-testid="stMainBlockContainer"] [data-testid="stMarkdownContainer"] p {{ max-width: 78ch; }}
[data-testid="stMainBlockContainer"] [data-testid="stAlert"] [data-testid="stMarkdownContainer"] p,
[data-testid="stMainBlockContainer"] [data-testid="stCaptionContainer"] p {{ max-width: none; }}

[data-testid="stExpander"] details {{ background: {PANEL}; border: 1px solid {RULE}; border-radius: 6px; }}
[data-testid="stExpander"] summary {{ padding: 0.4rem 0.75rem; }}
[data-testid="stExpander"] summary p {{ font-weight: 600; font-size: 0.9rem; }}
[data-testid="stPlotlyChart"] {{ background: {PANEL}; border: 1px solid {RULE}; border-radius: 6px;
    padding: 0.35rem 0.5rem 0.2rem; }}
[data-testid="stAlert"] {{ padding: 0.55rem 0.8rem; border-radius: 6px; }}
[data-testid="stAlert"] p {{ font-size: 0.88rem; max-width: none; }}

.stTabs [data-baseweb="tab-list"] {{ gap: 0.1rem; border-bottom: 1px solid {RULE}; }}
.stTabs [data-baseweb="tab"] {{ height: 2.3rem; padding: 0 0.8rem; }}
.stTabs [data-baseweb="tab"] p {{ font-size: 0.9rem; font-weight: 550; }}
.stTabs [data-baseweb="tab-panel"] {{ padding-top: 0.9rem; }}

[data-testid="stMetric"] {{ background: {PANEL}; border: 1px solid {RULE}; border-radius: 6px;
    padding: 0.5rem 0.75rem 0.55rem; }}
[data-testid="stMetricLabel"] p {{ font-size: 0.76rem; color: {MUTED}; white-space: normal; line-height: 1.2; }}
[data-testid="stMetricValue"] {{ font-size: 1.18rem; font-weight: 650; color: {INK};
    font-variant-numeric: tabular-nums; line-height: 1.35; }}

.st-key-lp_result {{ background: {PANEL}; border: 1px solid {RULE}; border-left: 4px solid {ORANGE};
    border-radius: 6px; padding: 0.8rem 1rem 0.9rem; }}
.st-key-lp_result [data-testid="stMetric"] {{ border: 0; padding: 0; background: transparent; }}
.st-key-lp_ee [data-testid="stMetricValue"] {{ font-size: 2.5rem; font-weight: 700; line-height: 1.1; }}
.st-key-lp_ee [data-testid="stMetricLabel"] p {{ font-size: 0.85rem; }}

.lp-brand {{ font-size: 1.45rem; font-weight: 750; letter-spacing: 0.04em; color: {INK}; line-height: 1; }}
.lp-brand-sub {{ font-size: 0.76rem; color: {MUTED}; margin: 0.2rem 0 0.5rem; }}
.lp-status {{ font-size: 0.86rem; color: {MUTED}; margin: 0 0 0.1rem; }}
.lp-status b {{ color: {INK}; font-weight: 650; font-variant-numeric: tabular-nums; }}
.lp-bar {{ display: flex; height: 22px; border-radius: 4px; overflow: hidden; gap: 2px; background: {PANEL}; }}
.lp-bar span {{ display: block; height: 100%; min-width: 2px; }}
.lp-bar-title {{ font-size: 0.8rem; color: {MUTED}; margin-bottom: 0.3rem; }}
.lp-key {{ display: flex; flex-wrap: wrap; gap: 0.2rem 1.2rem; margin-top: 0.4rem; font-size: 0.82rem;
    color: {INK}; font-variant-numeric: tabular-nums; }}
.lp-key i {{ display: inline-block; width: 10px; height: 10px; border-radius: 2px; margin-right: 0.35rem; }}
</style>
"""


# ------------------------------------------------------------------------------ state
def load_into_state(f: Formulation) -> None:
    """Put a formulation into the input widgets."""
    for name, value in f.to_dict().items():
        if name in ("custom_sizes", "custom_freqs", "size_min", "size_max"):
            continue
        st.session_state[f"f_{name}"] = value
    st.session_state["ui_conc_unit"] = "mM"
    st.session_state["ui_spread_mode"] = "SD (nm)"
    st.session_state["ui_grid_auto"] = f.size_min is None and f.size_max is None
    st.session_state["f_size_min"] = float(f.size_min) if f.size_min is not None else 1.0
    st.session_state["f_size_max"] = float(f.size_max) if f.size_max is not None else 1000.0
    if f.custom_sizes:
        st.session_state["ui_custom_text"] = "\n".join(
            f"{s:g}, {q:g}" for s, q in zip(f.custom_sizes, f.custom_freqs))


UI_DEFAULTS = {"ui_custom_text": "", "ui_lipid_mw": 750.0, "ui_conc_mg": 90.0, "ui_pdi": 0.04,
               "ui_cv_pct": 20.0, "ui_pay_drug_mw": 0.0, "ui_pay_lipid_mw": 0.0}


def init_state() -> None:
    ss = st.session_state
    if "f_mean_size" not in ss:
        load_into_state(Formulation())
    reference = Formulation().to_dict()
    reference.update(size_min=1.0, size_max=1000.0)
    for name, value in reference.items():
        if name not in ("custom_sizes", "custom_freqs"):
            ss.setdefault(f"f_{name}", value)
    for name, value in UI_DEFAULTS.items():
        ss.setdefault(name, value)
    # Streamlit forgets the value of a widget that is not drawn (e.g. the aspect ratio
    # while the shape is "sphere"); re-assigning keeps every input alive.
    for name in list(ss.keys()):
        if name.startswith(("f_", "ui_conc", "ui_lipid", "ui_pdi", "ui_cv", "ui_spread", "ui_pay",
                            "ui_grid", "ui_custom_text")):
            ss[name] = ss[name]


def cb_preset():
    load_into_state(PRESETS[st.session_state["ui_preset"]])


def cb_upload():
    up = st.session_state.get("ui_upload")
    if up is None:
        return
    try:
        load_into_state(Formulation.from_dict(json.loads(up.getvalue().decode("utf-8"))))
        st.session_state["ui_message"] = ("success", f"Loaded {up.name}")
    except (ValueError, TypeError, KeyError) as exc:
        st.session_state["ui_message"] = ("error", f"Could not read {up.name}: {exc}")


def cb_set(**values):
    for key, value in values.items():
        st.session_state[key] = value


def cb_set_variable(variable: str, value: float):
    """Write a solved/fitted value of an analysis variable into the inputs."""
    ss = st.session_state
    if variable == "cv":
        ss["ui_spread_mode"] = "CV (%)"
        ss["ui_cv_pct"] = float(value) * 100.0
    else:
        ss[f"f_{variable}"] = float(value)
        if variable == "aspect_ratio" and ss.get("f_shape") == "sphere":
            ss["f_shape"] = "prolate"


def cb_scenario_add():
    ss = st.session_state
    name = (ss.get("ui_scn_name") or "").strip() or f"Scenario {len(ss['ui_scenarios']) + 1}"
    ss["ui_scenarios"][name] = ss["ui_current"]
    ss["ui_scn_name"] = ""


def cb_scenario_remove(name: str):
    st.session_state["ui_scenarios"].pop(name, None)


def cb_scenario_load(name: str):
    load_into_state(Formulation.from_dict(st.session_state["ui_scenarios"][name]))


def cb_apply_solution():
    sol = st.session_state.get("ui_solution")
    if sol:
        load_into_state(Formulation.from_dict(sol))


def parse_table(text: str):
    """Parse 'size, frequency' lines (comma, tab, semicolon or space separated)."""
    sizes, freqs = [], []
    for line in text.splitlines():
        parts = line.replace(";", " ").replace(",", " ").replace("\t", " ").split()
        if len(parts) < 2:
            continue
        try:
            s, q = float(parts[0]), float(parts[1])
        except ValueError:
            continue  # header line
        sizes.append(s)
        freqs.append(q)
    return tuple(sizes), tuple(freqs)


# ---------------------------------------------------------------------------- helpers
def show(fig: go.Figure, height: int = 330) -> None:
    fig.update_layout(height=height, margin=dict(l=8, r=8, t=30, b=8),
                      paper_bgcolor="rgba(0,0,0,0)", plot_bgcolor="rgba(0,0,0,0)",
                      font=dict(size=12, color=INK),
                      legend=dict(orientation="h", yanchor="bottom", y=1.02, x=0),
                      hoverlabel=dict(namelength=-1))
    st.plotly_chart(fig, width="stretch", config={"displaylogo": False})


def table(df: pd.DataFrame, **kwargs) -> None:
    st.dataframe(df, width="stretch", hide_index=True, **kwargs)


def csv_bytes(df: pd.DataFrame) -> bytes:
    return df.to_csv(index=False).encode("utf-8")


def fkey(f: Formulation) -> str:
    return json.dumps(f.to_dict(), sort_keys=True)


@st.cache_data(show_spinner=False, max_entries=64)
def cached_sweep(key: str, variable: str, lo: float, hi: float, n: int, hold_cv: bool):
    f = Formulation.from_dict(json.loads(key))
    return an.sweep(f, variable, np.linspace(lo, hi, n), hold_cv)


@st.cache_data(show_spinner=False, max_entries=16)
def cached_map(key: str, vx: str, xlo: float, xhi: float, vy: str, ylo: float, yhi: float,
               n: int, hold_cv: bool):
    f = Formulation.from_dict(json.loads(key))
    xs, ys = np.linspace(xlo, xhi, n), np.linspace(ylo, yhi, n)
    return xs, ys, an.sweep2d(f, vx, xs, vy, ys, hold_cv)


@st.cache_data(show_spinner=False, max_entries=64)
def cached_sensitivity(key: str, rel: float, hold_cv: bool):
    return an.local_sensitivity(Formulation.from_dict(json.loads(key)), rel_change=rel,
                                hold_cv=hold_cv)


def stored(name: str, f: Formulation):
    """Result saved under ``name`` if it was computed for the current inputs."""
    saved = st.session_state.get(name)
    if saved is None:
        return None
    if saved[0] != fkey(f):
        st.info("The inputs have changed since this was calculated. Run it again to update.")
        return None
    return saved[1]


def default_range(f: Formulation, variable: str):
    v = an.get_value(f, variable)
    lo_lim, hi_lim = an.VARIABLES[variable][2]
    if variable == "aspect_ratio":
        return 1.0, max(4.0, 2 * v)
    if variable in ("defect_fraction",):
        return 0.0, 1.0
    if v <= 0:
        return lo_lim, min(hi_lim, 10.0)
    return max(lo_lim, 0.5 * v), min(hi_lim, 1.5 * v)


# ---------------------------------------------------------------------------- sidebar
def sidebar() -> Formulation:
    ss = st.session_state
    sb = st.sidebar
    sb.markdown(f'<div class="lp-brand">LEEPO</div><div class="lp-brand-sub">Liposome encapsulation '
                f'efficiency predictor and optimizer, version {__version__}</div>',
                unsafe_allow_html=True)

    with sb.expander("Presets, save & load"):
        st.selectbox("Example formulations", list(PRESETS), key="ui_preset")
        st.button("Load example", on_click=cb_preset, width="stretch")
        st.file_uploader("Load a saved formulation (.json)", type="json", key="ui_upload",
                         on_change=cb_upload)
        if "ui_message" in ss:
            kind, text = ss.pop("ui_message")
            (st.success if kind == "success" else st.error)(text)

    with sb.expander("Lipid & sample", expanded=True):
        unit = st.radio("Lipid concentration unit", ["mM", "mg/mL"], horizontal=True,
                        key="ui_conc_unit")
        if unit == "mM":
            c1, c2 = st.columns(2, vertical_alignment="bottom")
            c1.number_input("Lipid (mM)", min_value=0.001, step=5.0,
                            format="%.3f", key="f_lipid_conc",
                            help="Total concentration of all bilayer-forming molecules, including "
                                 "cholesterol. The sample volume does not change the EE; it "
                                 "scales the vesicle number and the volumes.")
            conc = ss["f_lipid_conc"]
        else:
            c1, c2 = st.columns(2)
            c1.number_input("Lipid (mg/mL)", min_value=0.001, step=5.0, key="ui_conc_mg")
            c2.number_input("Mean MW (g/mol)", min_value=1.0, step=10.0, key="ui_lipid_mw",
                            help="Mole-fraction-weighted mean molecular weight of the lipid mixture.")
            conc = mg_per_ml_to_mM(ss["ui_conc_mg"], ss["ui_lipid_mw"])
            st.caption(f"= {conc:.2f} mM")
            c2 = st.container()
        c2.number_input("Volume (mL)", min_value=0.001, step=0.5, format="%.3f",
                        key="f_volume")
        c1, c2 = st.columns(2, vertical_alignment="bottom")
        c1.number_input("Area (nm²)", min_value=0.05, max_value=3.0, step=0.005,
                        format="%.4f", key="f_lipid_area",
                        help="Mean membrane area per lipid molecule in the mixture "
                             "(1 nm² = 100 Å²). Measured areas and bilayer thicknesses are in "
                             "the Reference data tab.")
        c2.number_input("Bilayer (nm)", min_value=0.5, max_value=20.0, step=0.1,
                        format="%.2f", key="f_bilayer_thickness")

    with sb.expander("Vesicle size", expanded=True):
        st.selectbox("Size distribution", list(dist.DISTRIBUTIONS), key="f_distribution",
                     format_func=dist.DISTRIBUTIONS.get)
        distribution = ss["f_distribution"]
        custom_sizes = custom_freqs = None
        sd = ss.get("f_size_sd", 0.0)
        if distribution == "custom":
            st.text_area("Measured histogram: one 'size (nm), frequency' pair per line",
                         key="ui_custom_text", height=150,
                         placeholder="80, 0.5\n100, 3.1\n120, 8.4\n...")
            up = st.file_uploader("...or upload a two-column CSV", type=["csv", "txt"],
                                  key="ui_custom_upload")
            text = up.getvalue().decode("utf-8", errors="replace") if up else ss["ui_custom_text"]
            custom_sizes, custom_freqs = parse_table(text)
            st.caption(f"{len(custom_sizes)} points read")
            if len(custom_sizes) >= 2:
                arr, fr = np.array(custom_sizes), np.array(custom_freqs)
                ss["f_mean_size"] = float(np.sum(arr * fr) / np.sum(fr)) if fr.sum() > 0 else 100.0
        else:
            st.number_input("Mean size - diameter (nm)", min_value=1.0, step=5.0, format="%.2f",
                            key="f_mean_size")
            if distribution != "monodisperse":
                mode = st.radio("Width given as", ["SD (nm)", "PDI", "CV (%)"], horizontal=True,
                                key="ui_spread_mode")
                if mode == "SD (nm)":
                    st.number_input("Standard deviation (nm)", min_value=0.0, step=1.0,
                                    format="%.2f", key="f_size_sd")
                    sd = ss["f_size_sd"]
                elif mode == "PDI":
                    st.number_input("Polydispersity index", min_value=0.0, max_value=1.0,
                                    step=0.01, format="%.3f", key="ui_pdi",
                                    help="DLS cumulants PDI. SD = mean × √PDI.")
                    sd = ss["f_mean_size"] * float(np.sqrt(ss["ui_pdi"]))
                    st.caption(f"SD = {sd:.2f} nm")
                else:
                    st.number_input("Coefficient of variation (%)", min_value=0.0, step=1.0,
                                    key="ui_cv_pct")
                    sd = ss["f_mean_size"] * ss["ui_cv_pct"] / 100.0
                    st.caption(f"SD = {sd:.2f} nm")
        if distribution == "bimodal":
            st.caption("Second population")
            c1, c2 = st.columns(2)
            c1.number_input("Mean size (nm)", min_value=1.0, step=10.0, format="%.2f",
                            key="f_mean_size2")
            c2.number_input("SD (nm)", min_value=0.0, step=5.0, format="%.2f", key="f_size_sd2")
            st.slider("Share of vesicles in the second population", 0.0, 1.0, step=0.01,
                      key="f_fraction2",
                      help="As a share of the measured signal (number, volume or intensity, "
                           "as chosen below).")
        if distribution != "monodisperse":
            st.selectbox("The size data are weighted by", list(WEIGHTING_LABELS), key="f_weighting",
                         format_func=WEIGHTING_LABELS.get,
                         help="The model counts vesicles, so it needs a number-weighted "
                              "distribution. Intensity- or volume-weighted data over-represent "
                              "large vesicles; LEEPO converts them (÷ Dⁿ) before use. The paper "
                              "used DLS values directly, i.e. 'Number'.")
            if ss["f_weighting"] == "custom":
                st.number_input("Diameter exponent n", min_value=0.0, max_value=8.0, step=0.5,
                                key="f_weighting_exponent",
                                help="Signal per vesicle ∝ Dⁿ. Solid Rayleigh scatterers: 6; "
                                     "thin hollow shells: about 4; volume: 3.")

    with sb.expander("Vesicle shape"):
        st.selectbox("Shape", list(SHAPE_LABELS), key="f_shape", format_func=SHAPE_LABELS.get)
        if ss["f_shape"] != "sphere":
            c1, c2 = st.columns(2, vertical_alignment="bottom")
            c1.number_input("Aspect ratio", min_value=1.0, max_value=50.0,
                            step=0.1, format="%.2f", key="f_aspect_ratio",
                            help="Long axis ÷ short axis.")
            c2.number_input("Its spread (SD)", min_value=0.0, max_value=10.0, step=0.05,
                            format="%.2f", key="f_aspect_ratio_sd",
                            help="0 = every ellipsoidal vesicle has the same aspect ratio. "
                                 "Otherwise a normal spread, cut off at 1 (a sphere).")
            st.slider("Fraction of vesicles that are ellipsoidal", 0.0, 1.0, step=0.05,
                      key="f_nonspherical_fraction", help="The remainder are spheres.")
            st.selectbox("The measured size is the", list(SIZE_DEFINITIONS),
                         key="f_size_definition", format_func=SIZE_DEFINITIONS.get,
                         help="How a single 'size' maps onto an ellipsoid. DLS and NTA report "
                              "the hydrodynamic diameter.")

    with sb.expander("Membrane & solute (advanced)"):
        st.number_input("Lamellarity (bilayers per vesicle)", min_value=1, max_value=20, step=1,
                        key="f_lamellarity")
        if ss["f_lamellarity"] > 1:
            st.number_input("Water layer between bilayers (nm)", min_value=0.0, step=0.5,
                            key="f_interlamellar_water")
        st.number_input("Outer hydration / PEG layer (nm)", min_value=0.0, step=0.5,
                        key="f_outer_layer",
                        help="Thickness of a surface layer that is part of the measured "
                             "(hydrodynamic) size but not of the bilayer, e.g. a PEG corona.")
        st.number_input("Solute hydrodynamic radius (nm)", min_value=0.0, step=0.5,
                        key="f_solute_radius",
                        help="Large solutes (proteins, nucleic acids) cannot approach the "
                             "membrane closer than their radius. 0 = small molecule.")
        st.selectbox("EE is the fraction of", list(EE_BASES), key="f_ee_basis",
                     format_func=EE_BASES.get,
                     help="The paper divides by the whole sample volume. 'Aqueous' leaves out "
                          "the volume taken up by the membranes themselves.")
        st.divider()
        st.slider("Defect fraction", 0.0, 1.0, step=0.01, key="f_defect_fraction",
                  help="Empirical: fraction of vesicles whose bilayer is thinner than normal "
                       "(packing defects, interdigitation). 0 = published model.")
        if ss["f_defect_fraction"] > 0:
            st.slider("Defective bilayer thickness (× normal)", 0.05, 1.0, step=0.05,
                      key="f_defect_thickness_ratio")
            st.selectbox("Defects are", list(DEFECT_WEIGHTINGS), key="f_defect_weighting",
                         format_func=DEFECT_WEIGHTINGS.get)

    with sb.expander("Process"):
        st.number_input("Dilution after the vesicles formed (×)", min_value=1.0, step=1.0,
                        format="%.2f", key="f_dilution_factor",
                        help="Final volume ÷ volume in which the vesicles closed. Vesicles made "
                             "in a concentrated dispersion (e.g. reverse-phase evaporation) and "
                             "then diluted with drug-free buffer keep what they trapped. Enter "
                             "the FINAL lipid concentration and sample volume above. 1 = no "
                             "dilution.")

    with sb.expander("Numerical settings"):
        st.checkbox("Choose the size range automatically", key="ui_grid_auto")
        if not ss["ui_grid_auto"]:
            c1, c2 = st.columns(2)
            c1.number_input("Min size (nm)", min_value=0.01, step=1.0, key="f_size_min")
            c2.number_input("Max size (nm)", min_value=0.02, step=50.0, key="f_size_max")
        st.number_input("Integration points", min_value=10, max_value=200000, step=500,
                        key="f_grid_points",
                        help="The original spreadsheet used 1000 points from 1 to 1000 nm.")

    values = {name[2:]: ss[name] for name in ss if name.startswith("f_")}
    values.update(lipid_conc=float(conc), size_sd=float(sd), custom_sizes=custom_sizes,
                  custom_freqs=custom_freqs)
    if ss["ui_grid_auto"]:
        values.update(size_min=None, size_max=None)
    known = set(Formulation.__dataclass_fields__)
    f = Formulation(**{k: v for k, v in values.items() if k in known})

    sb.download_button("Save this formulation (.json)", json.dumps(f.to_dict(), indent=2),
                       file_name="leepo_formulation.json", mime="application/json",
                       width="stretch")
    return f


# -------------------------------------------------------------------------------- tabs
def volume_bar(f: Formulation, r) -> str:
    """One bar for the whole sample: trapped water, membrane, everything outside."""
    trapped = min(max(r.internal_volume / f.volume, 0.0), 1.0)
    membrane = min(max(r.membrane_volume / f.volume, 0.0), 1.0 - trapped)
    outside = max(1.0 - trapped - membrane, 0.0)
    parts = [("Trapped inside vesicles", trapped, ORANGE), ("Membrane", membrane, "#5b6776"),
             ("Outside the vesicles", outside, "#cfd6df")]
    bar = "".join(f'<span style="width:{100 * v:.3f}%;background:{c}"></span>'
                  for _, v, c in parts if v > 0)
    key = "".join(f'<span><i style="background:{c}"></i>{name} {100 * v:.1f} %</span>'
                  for name, v, c in parts)
    return (f'<div class="lp-bar-title">Where the {f.volume:g} mL of sample is</div>'
            f'<div class="lp-bar" role="img" aria-label="Sample volume split">{bar}</div>'
            f'<div class="lp-key">{key}</div>')


def status_line(f: Formulation, r) -> None:
    shape = "spheres" if f.shape == "sphere" else f"{f.shape} ellipsoids ({f.aspect_ratio:g}:1)"
    size = (f"{f.mean_size:g} nm" if f.distribution == "monodisperse"
            else f"{f.mean_size:g} ± {f.size_sd:.3g} nm")
    st.markdown(f'<div class="lp-status">Current formulation: <b>{size}</b> {shape}, '
                f'<b>{f.lipid_conc:g} mM</b> lipid, area <b>{f.lipid_area:g} nm²</b>, bilayer '
                f'<b>{f.bilayer_thickness:g} nm</b>. Predicted EE <b>{r.ee:.2f} %</b></div>',
                unsafe_allow_html=True)


def tab_prediction(f: Formulation, r) -> None:
    with st.container(key="lp_result"):
        a, b = st.columns([1, 3], vertical_alignment="center")
        with a.container(key="lp_ee"):
            st.metric("Encapsulation efficiency", f"{r.ee:.2f} %")
        b.markdown(volume_bar(f, r), unsafe_allow_html=True)
        c = st.columns(6)
        c[0].metric("Trapped volume", f"{r.internal_volume:.4g} mL",
                    help=f"of {f.volume:g} mL sample")
        c[1].metric("Vesicles in sample", f"{r.total_vesicles:.3e}",
                    help=f"{r.vesicles_per_ml:.3e} per mL")
        c[2].metric("Entrapment", f"{r.entrapment:.3f} µL/µmol",
                    help="Trapped volume per µmol lipid")
        c[3].metric("Lipids per vesicle", f"{r.lipids_per_vesicle:,.0f}", help="Mean over vesicles")
        c[4].metric("Vesicle volume fraction", f"{r.vesicle_volume_fraction:.1%}",
                    help="Share of the sample occupied by vesicles (membrane + interior). "
                         "Separate spheres cannot pack above about 64 %.")
        c[5].metric("Number-mean size", f"{r.number_mean_size:.1f} nm",
                    help=f"Number SD {r.number_sd_size:.1f} nm; the average trapped microlitre "
                         f"sits in vesicles of {r.volume_mean_size:.1f} nm.")
    for w in r.warnings:
        st.warning(w)
    try:
        lim = packing_limit(f)
        if lim["lipid_conc"] > f.lipid_conc * f.dilution_factor:
            st.caption(f"Ceiling for these vesicles: adding lipid can raise the EE to about "
                       f"**{lim['ee']:.0f} %**, reached at {lim['lipid_conc']:.0f} mM lipid, where "
                       f"the vesicles fill {lim['max_volume_fraction']:.0%} of the volume and "
                       "cannot pack any closer. Beyond that, only larger vesicles help.")
    except ValueError:
        pass

    left, right = st.columns([3, 2])
    with left:
        st.subheader("Where the trapped volume is")
        if r.size.size > 1:
            pw = r.pdf * r.quad_weight
            number = 100 * r.pdf
            trapped = r.entrapped_density / r.internal_volume * 100 if r.internal_volume > 0 else number * 0
            keep = (number > 0.002 * number.max()) | (trapped > 0.002 * trapped.max())
            x = r.size[keep]
            fig = go.Figure()
            fig.add_scatter(x=x, y=number[keep], name="Vesicles (number)", mode="lines",
                            line=dict(color=BLUE, width=2),
                            hovertemplate="%{y:.3f} % of vesicles per nm<extra></extra>")
            fig.add_scatter(x=x, y=trapped[keep], name="Trapped volume", mode="lines",
                            line=dict(color=ORANGE, width=2),
                            hovertemplate="%{y:.3f} % of trapped volume per nm<extra></extra>")
            fig.update_layout(xaxis_title="Vesicle size (nm)", yaxis_title="Share per nm of size (%)",
                              hovermode="x unified")
            show(fig)
            half = float(np.interp(0.5, np.cumsum(pw * r.vesicle_internal_volume)
                                   / np.sum(pw * r.vesicle_internal_volume), r.size))
            st.caption(f"Large vesicles hold a disproportionate share of the trapped volume: "
                       f"half of it is in vesicles larger than {half:.0f} nm, while the "
                       f"number-mean size is {r.number_mean_size:.0f} nm.")
        else:
            st.info("Monodisperse sample: every vesicle has the same size.")
    with right:
        st.subheader("Model comparison")
        xu, mono = published_model(f), monodisperse(f)
        names = ["This model", "Xu et al. 2012<br>(spheres, unilamellar)", "Monodisperse<br>(no size spread)"]
        vals = [r.ee, xu.ee, mono.ee]
        fig = go.Figure(go.Bar(x=names, y=vals, marker_color=[BLUE, GREY, GREY], width=0.55,
                               text=[f"{v:.2f} %" for v in vals], textposition="outside",
                               hovertemplate="%{y:.2f} %<extra></extra>"))
        fig.update_layout(yaxis_title="Predicted EE (%)", yaxis_range=[0, max(vals) * 1.2 + 1],
                          showlegend=False)
        show(fig)

    st.subheader("Compare with a measurement")
    c1, c2, c3 = st.columns([1, 1, 3])
    measured = c1.number_input("Measured EE (%)", min_value=0.0, max_value=100.0, value=None,
                               step=0.5, key="ui_measured", placeholder="optional")
    measured_sd = c2.number_input("± SD", min_value=0.0, value=0.0, step=0.1, key="ui_measured_sd")
    if measured is not None:
        c3.metric("Measured − predicted", f"{measured - r.ee:+.2f} points")
        st.info(an.interpret_deviation(r.ee, measured, measured_sd))
        st.caption("Use the *Solve & calibrate* tab to find the parameter value that would "
                   "explain the measurement.")

    with st.expander("Drug payload"):
        st.caption("Assumes the drug is dissolved in the hydration medium and is equally "
                   "concentrated inside and outside the vesicles (passive loading).")
        c1, c2, c3 = st.columns(3)
        dconc = c1.number_input("Drug concentration (mg/mL)", min_value=0.0, value=1.0, step=0.5)
        dmw = c2.number_input("Drug MW (g/mol)", min_value=0.0, step=10.0, key="ui_pay_drug_mw",
                              help="Optional: enables molecules per vesicle and the share of "
                                   "vesicles that contain no drug molecule. Can be set from the "
                                   "solute library in the Reference data tab.")
        lmw = c3.number_input("Mean lipid MW (g/mol)", min_value=0.0, step=10.0,
                              key="ui_pay_lipid_mw",
                              help="Optional: enables the drug-to-lipid weight ratio. Can be set "
                                   "from the composition builder in the Reference data tab.")
        pay = payload(r, dconc, dmw or None, lmw or None)
        table(pd.DataFrame({"Quantity": list(pay), "Value": [f"{v:.5g}" for v in pay.values()]}))

    with st.expander("All results, per-size table and downloads"):
        summary = pd.DataFrame({"Quantity": list(r.summary()), "Value": list(r.summary().values())})
        table(summary.assign(Value=summary["Value"].map(lambda v: f"{v:.6g}")))
        profile = r.profile()
        table(profile, height=260)
        c1, c2 = st.columns(2)
        c1.download_button("Download summary (CSV)", csv_bytes(summary), "leepo_summary.csv",
                           "text/csv", width="stretch")
        c2.download_button("Download per-size table (CSV)", csv_bytes(profile),
                           "leepo_size_profile.csv", "text/csv", width="stretch")


FIELD_LABELS = {
    "lipid_conc": "Lipid concentration (mM)", "volume": "Sample volume (mL)",
    "lipid_area": "Lipid molecular area (nm²)", "bilayer_thickness": "Bilayer thickness (nm)",
    "mean_size": "Mean size (nm)", "size_sd": "Size SD (nm)", "distribution": "Size distribution",
    "weighting": "Size weighting", "weighting_exponent": "Weighting exponent",
    "custom_sizes": "Histogram sizes", "custom_freqs": "Histogram frequencies",
    "mean_size2": "2nd population mean (nm)", "size_sd2": "2nd population SD (nm)",
    "fraction2": "2nd population share", "shape": "Shape", "aspect_ratio": "Aspect ratio",
    "aspect_ratio_sd": "Aspect-ratio SD", "nonspherical_fraction": "Ellipsoidal fraction",
    "size_definition": "Size definition", "lamellarity": "Lamellarity",
    "interlamellar_water": "Inter-lamellar water (nm)", "outer_layer": "Outer layer (nm)",
    "defect_fraction": "Defect fraction", "defect_thickness_ratio": "Defect thickness ratio",
    "defect_weighting": "Defect weighting", "solute_radius": "Solute radius (nm)",
    "ee_basis": "EE basis", "dilution_factor": "Dilution (×)", "size_min": "Grid min (nm)",
    "size_max": "Grid max (nm)", "grid_points": "Grid points",
}


def tab_compare(f: Formulation, r) -> None:
    ss = st.session_state
    st.markdown(
        "Keep several formulations side by side. Set up a formulation in the sidebar, give it a "
        "name and add it; then change the inputs and add the next one.")
    c1, c2 = st.columns([3, 1], vertical_alignment="bottom")
    c1.text_input("Name for the current formulation", key="ui_scn_name",
                  placeholder="e.g. 100 nm extruded, 80 mM")
    c2.button("Add current formulation", on_click=cb_scenario_add, width="stretch", type="primary")
    saved = ss["ui_scenarios"]
    if not saved:
        st.info("No scenarios saved yet.")
        return
    scenarios = {name: Formulation.from_dict(d) for name, d in saved.items()}
    if ss["ui_current"] not in saved.values():
        scenarios["(current inputs)"] = f
    try:
        df = an.compare(scenarios)
    except ValueError as exc:
        st.error(str(exc))
        return
    colors = [GREY if n == "(current inputs)" else BLUE for n in df["scenario"]]
    fig = go.Figure(go.Bar(x=df["scenario"], y=df["ee"], marker_color=colors, width=0.55,
                           text=[f"{v:.1f} %" for v in df["ee"]], textposition="outside",
                           hovertemplate="%{x}<br>EE %{y:.2f} %<extra></extra>"))
    fig.update_layout(yaxis_title="Predicted EE (%)", yaxis_range=[0, df["ee"].max() * 1.2 + 1],
                      showlegend=False)
    show(fig, height=340)
    shown = df.rename(columns={
        "scenario": "Scenario", "ee": "EE (%)", "entrapment": "Entrapment (µL/µmol)",
        "internal_volume": "Trapped volume (mL)", "total_vesicles": "Vesicles",
        "volume_fraction": "Vesicle volume fraction", "lipids_per_vesicle": "Lipids per vesicle",
        "number_mean_size": "Number-mean size (nm)", "warnings": "Warnings"})
    table(shown.style.format({"EE (%)": "{:.2f}", "Entrapment (µL/µmol)": "{:.3f}",
                              "Trapped volume (mL)": "{:.4g}", "Vesicles": "{:.3e}",
                              "Vesicle volume fraction": "{:.1%}", "Lipids per vesicle": "{:,.0f}",
                              "Number-mean size (nm)": "{:.1f}"}))

    names = list(scenarios)
    if len(names) > 1:
        st.subheader("What differs")
        ref = st.selectbox("Compare every scenario with", names, key="ui_scn_ref")
        fields_ = sorted({k for n in names for k in an.differences(scenarios[ref], scenarios[n])},
                         key=list(FIELD_LABELS).index)
        if fields_:
            rows = []
            for k in fields_:
                row = {"Input": FIELD_LABELS[k]}
                for n in names:
                    v = getattr(scenarios[n], k)
                    row[n] = (f"{len(v)} points" if isinstance(v, tuple)
                              else "auto" if v is None else f"{v:g}" if isinstance(v, float) else str(v))
                rows.append(row)
            table(pd.DataFrame(rows))
        else:
            st.caption("All scenarios have identical inputs.")

    st.subheader("Manage")
    for name in list(saved):
        c1, c2, c3 = st.columns([4, 1, 1], vertical_alignment="center")
        c1.write(name)
        c2.button("Load", key=f"ui_scn_load_{name}", on_click=cb_scenario_load, args=(name,),
                  width="stretch")
        c3.button("Remove", key=f"ui_scn_rm_{name}", on_click=cb_scenario_remove, args=(name,),
                  width="stretch")
    st.download_button("Download all scenarios (.json)", json.dumps(saved, indent=2),
                       "leepo_scenarios.json", "application/json")


def variable_options(f: Formulation, include=None):
    opts = [v for v in an.VARIABLES if v != "size_sd"]
    if f.lamellarity == 1:
        opts.remove("interlamellar_water")
    return [v for v in opts if include is None or v in include]


def tab_sensitivity(f: Formulation, r) -> None:
    hold_cv = st.checkbox("When the mean size changes, keep the relative width (SD / mean) constant",
                          value=True, key="ui_hold_cv")
    key = fkey(f)

    st.subheader("Which inputs matter most here?")
    rel = st.slider("Change each input by ±", 1, 50, 10, format="%d %%", key="ui_rel") / 100
    sens = cached_sensitivity(key, rel, hold_cv)
    order = sens.iloc[::-1]
    fig = go.Figure()
    fig.add_bar(y=order["label"], x=order["delta_low"], orientation="h", name=f"Input −{rel:.0%}",
                marker_color=BLUE, hovertemplate="EE %{x:+.2f} points<extra></extra>")
    fig.add_bar(y=order["label"], x=order["delta_high"], orientation="h", name=f"Input +{rel:.0%}",
                marker_color=ORANGE, hovertemplate="EE %{x:+.2f} points<extra></extra>")
    fig.update_layout(barmode="overlay", xaxis_title="Change in predicted EE (percentage points)")
    fig.add_vline(x=0, line_color=GREY, line_width=1)
    show(fig, height=90 + 46 * len(sens))
    st.caption("Elasticity = % change in EE per % change in the input: "
               + "; ".join(f"{row.label.split(' (')[0]} {row.elasticity:+.2f}"
                           for row in sens.itertuples()))

    st.subheader("Sweep one input")
    opts = variable_options(f)
    c1, c2, c3, c4 = st.columns([2, 1, 1, 1])
    var = c1.selectbox("Input", opts, format_func=an.label, key="ui_sweep_var")
    lo0, hi0 = default_range(f, var)
    lo = c2.number_input("From", value=float(lo0), key=f"ui_sweep_lo_{var}", format="%.4g")
    hi = c3.number_input("To", value=float(hi0), key=f"ui_sweep_hi_{var}", format="%.4g")
    n = c4.number_input("Points", min_value=3, max_value=400, value=41, key="ui_sweep_n")
    if hi > lo:
        try:
            df = cached_sweep(key, var, float(lo), float(hi), int(n), hold_cv)
            fig = go.Figure(go.Scatter(x=df[var], y=df["ee"], mode="lines",
                                       line=dict(color=BLUE, width=2), name="Predicted EE",
                                       hovertemplate="EE %{y:.2f} %<extra></extra>"))
            current = an.get_value(f, var)
            if lo <= current <= hi:
                fig.add_scatter(x=[current], y=[r.ee], mode="markers", name="Current formulation",
                                marker=dict(color=ORANGE, size=11, line=dict(color="white", width=2)),
                                hovertemplate="Current: EE %{y:.2f} %<extra></extra>")
            fig.update_layout(xaxis_title=an.label(var), yaxis_title="Predicted EE (%)",
                              hovermode="x unified")
            show(fig)
            if df["volume_fraction"].max() > 0.64:
                limit = df.loc[df["volume_fraction"] > 0.64, var].iloc[0]
                st.warning(f"Beyond {an.label(var, unit=False).lower()} ≈ {limit:.4g} the vesicles "
                           "would fill more than 64 % of the sample (random close packing); "
                           "predictions there are not physically attainable.")
            st.download_button("Download sweep (CSV)", csv_bytes(df), f"leepo_sweep_{var}.csv",
                               "text/csv")
        except ValueError as exc:
            st.error(str(exc))
    else:
        st.error("'To' must be larger than 'From'.")

    st.subheader("Map two inputs")
    c1, c2, c3 = st.columns([2, 2, 1])
    vx = c1.selectbox("Horizontal axis", opts, index=opts.index("mean_size"), format_func=an.label,
                      key="ui_map_x")
    y_opts = [o for o in opts if o != vx]
    vy = c2.selectbox("Vertical axis", y_opts,
                      index=y_opts.index("lipid_conc") if "lipid_conc" in y_opts else 0,
                      format_func=an.label, key="ui_map_y")
    res = c3.number_input("Grid", min_value=5, max_value=60, value=25, key="ui_map_n",
                          help="Points per axis")
    c = st.columns(4)
    xr, yr = default_range(f, vx), default_range(f, vy)
    xlo = c[0].number_input(f"{an.label(vx, False)} from", value=float(xr[0]), key=f"ui_mx0_{vx}", format="%.4g")
    xhi = c[1].number_input("to", value=float(xr[1]), key=f"ui_mx1_{vx}", format="%.4g")
    ylo = c[2].number_input(f"{an.label(vy, False)} from", value=float(yr[0]), key=f"ui_my0_{vy}", format="%.4g")
    yhi = c[3].number_input("to", value=float(yr[1]), key=f"ui_my1_{vy}", format="%.4g")
    if st.button("Draw map", key="ui_map_go") or st.session_state.get("ui_map_drawn"):
        st.session_state["ui_map_drawn"] = True
        if xhi > xlo and yhi > ylo:
            try:
                with st.spinner("Calculating..."):
                    xs, ys, z = cached_map(key, vx, float(xlo), float(xhi), vy, float(ylo),
                                           float(yhi), int(res), hold_cv)
                fig = go.Figure(go.Contour(
                    x=xs, y=ys, z=z, colorscale=[[i / 4, c_] for i, c_ in enumerate(SEQUENTIAL)],
                    contours=dict(showlabels=True, labelfont=dict(size=11)),
                    colorbar=dict(title="EE (%)"), line_width=0.5,
                    hovertemplate=f"{an.label(vx)}: %{{x:.4g}}<br>{an.label(vy)}: %{{y:.4g}}"
                                  "<br>EE %{z:.2f} %<extra></extra>"))
                cx, cy = an.get_value(f, vx), an.get_value(f, vy)
                if xlo <= cx <= xhi and ylo <= cy <= yhi:
                    fig.add_scatter(x=[cx], y=[cy], mode="markers", name="Current formulation",
                                    marker=dict(color=ORANGE, size=12, line=dict(color="white", width=2)),
                                    hovertemplate="Current formulation<extra></extra>")
                fig.update_layout(xaxis_title=an.label(vx), yaxis_title=an.label(vy))
                show(fig, height=480)
            except ValueError as exc:
                st.error(str(exc))
        else:
            st.error("Each 'to' value must be larger than its 'from' value.")


def tab_screening(f: Formulation) -> None:
    st.markdown(
        "Simulated full-factorial design, as in the spreadsheet published with the paper: every "
        "combination of the chosen levels is run through the model, then a multiple linear "
        "regression with ANOVA shows which factors significantly drive the EE **in that range**.")
    defaults = {"mean_size": (True, 100.0, 30.0, 3), "bilayer_thickness": (True, 4.0, 0.4, 3),
                "lipid_area": (True, 0.36, 0.03, 3), "lipid_conc": (True, 50.0, 30.0, 3),
                "cv": (False, 0.10, 0.10, 3), "aspect_ratio": (False, 1.0, 0.5, 3),
                "defect_fraction": (False, 0.0, 0.1, 3), "solute_radius": (False, 0.0, 1.0, 3),
                "outer_layer": (False, 0.0, 2.0, 3)}
    plan = pd.DataFrame([{"Use": d[0], "Factor": an.label(v), "Start": d[1], "Increment": d[2],
                          "Steps": d[3], "_var": v} for v, d in defaults.items()])
    edited = st.data_editor(
        plan, hide_index=True, width="stretch", key="ui_plan",
        column_config={"_var": None, "Factor": st.column_config.TextColumn(disabled=True),
                       "Steps": st.column_config.NumberColumn(min_value=1, max_value=20, step=1,
                                                              help="Levels = steps + 1"),
                       "Start": st.column_config.NumberColumn(format="%.4g"),
                       "Increment": st.column_config.NumberColumn(format="%.4g")})
    chosen = edited[edited["Use"]]
    c1, c2, c3 = st.columns([2, 1, 1])
    vary_cv = "cv" in set(chosen["_var"])
    hold_cv = c1.checkbox("Size SD follows the mean size (constant SD / mean)", value=True,
                          key="ui_scr_hold", disabled=vary_cv)
    cv_val = c1.number_input("SD / mean used for all runs", min_value=0.0, max_value=2.0,
                             value=0.20, step=0.05, key="ui_scr_cv", disabled=vary_cv or not hold_cv,
                             help="The spreadsheet fixed this at 0.20.")
    ee_min = c2.number_input("Keep runs with EE ≥ (%)", value=0.0, key="ui_scr_min")
    ee_max = c3.number_input("and EE ≤ (%)", value=100.0, key="ui_scr_max")
    n_runs = int(np.prod(chosen["Steps"].astype(int) + 1)) if len(chosen) else 0
    st.caption(f"{n_runs:,} combinations")
    if n_runs > 200000:
        st.error("Too many combinations; reduce the number of steps.")
        return
    if st.button("Run screening", type="primary", disabled=n_runs == 0, key="ui_scr_go"):
        factor_levels = {row["_var"]: an.levels(row["Start"], row["Increment"], row["Steps"])
                         for _, row in chosen.iterrows()}
        base = f.with_(cv=cv_val) if (hold_cv and not vary_cv) else f
        bar = st.progress(0.0)
        try:
            df = an.factorial(base, factor_levels, hold_cv=hold_cv or vary_cv, ee_min=ee_min,
                              ee_max=ee_max, progress=bar.progress)
            st.session_state["ui_scr_result"] = (fkey(f), (df, list(factor_levels), n_runs))
        except ValueError as exc:
            st.session_state.pop("ui_scr_result", None)
            st.error(f"Screening failed: {exc}")
        bar.empty()

    saved = stored("ui_scr_result", f)
    if saved is None:
        return
    df, factors, total = saved
    if df.empty:
        st.warning("No combination meets the EE criteria.")
        return
    best, worst = df.loc[df["ee"].idxmax()], df.loc[df["ee"].idxmin()]
    c = st.columns(4)
    c[0].metric("Combinations", f"{total:,}")
    c[1].metric("Meeting criteria", f"{len(df):,}")
    c[2].metric("Lowest EE", f"{worst['ee']:.2f} %")
    c[3].metric("Highest EE", f"{best['ee']:.2f} %")
    st.caption("Highest EE at: " + ", ".join(f"{an.label(v)} = {best[v]:.4g}" for v in factors))

    st.subheader("Main effects")
    fig = make_subplots(rows=1, cols=len(factors), shared_yaxes=True, horizontal_spacing=0.03)
    for i, v in enumerate(factors, start=1):
        means = df.groupby(v)["ee"].mean()
        fig.add_scatter(x=means.index, y=means.values, mode="lines+markers", row=1, col=i,
                        line=dict(color=BLUE, width=2), marker=dict(size=8), showlegend=False,
                        hovertemplate="mean EE %{y:.2f} %<extra></extra>")
        fig.update_xaxes(title_text=an.label(v), row=1, col=i)
    fig.update_yaxes(title_text="Mean EE (%)", row=1, col=1)
    show(fig, height=300)

    try:
        reg = an.linear_regression(df, factors)
    except ValueError as exc:
        st.info(f"Regression not available: {exc}")
        reg = None
    if reg is not None:
        st.subheader("Multiple linear regression and ANOVA")
        c = st.columns(4)
        c[0].metric("R²", f"{reg.r_squared:.4f}")
        c[1].metric("Adjusted R²", f"{reg.adj_r_squared:.4f}")
        c[2].metric("Standard error", f"{reg.std_error:.3f}")
        c[3].metric("Runs", f"{reg.n_obs:,}")
        coef = reg.coefficients.copy()
        coef["term"] = [t if t == "Intercept" else an.label(t) for t in coef["term"]]
        coef["p_value"] = coef["p_value"].map(lambda p: "<0.0001" if p < 1e-4 else f"{p:.4f}")
        coef.columns = ["Term", "Coefficient", "Std. error", "t", "p-value", "Significance"]
        table(coef.style.format({"Coefficient": "{:.5g}", "Std. error": "{:.4g}", "t": "{:.3f}"}))
        st.caption("*** p < 0.001 · ** p < 0.01 · * p < 0.05 · blank = not significant in this range")
        anova = reg.anova.copy()
        anova["p_value"] = anova["p_value"].map(
            lambda p: "" if pd.isna(p) else "<0.0001" if p < 1e-4 else f"{p:.4f}")
        anova.columns = ["Source", "Sum of squares", "DF", "Mean square", "F", "p-value"]
        table(anova.style.format({"Sum of squares": "{:.4f}", "Mean square": "{:.4f}", "F": "{:.2f}"},
                                 na_rep=""))
        fig = go.Figure()
        lim = [min(df["ee"].min(), reg.fitted.min()), max(df["ee"].max(), reg.fitted.max())]
        fig.add_scatter(x=lim, y=lim, mode="lines", line=dict(color=GREY, width=1, dash="dash"),
                        name="Perfect linear fit", hoverinfo="skip")
        fig.add_scatter(x=df["ee"], y=reg.fitted, mode="markers", name="Runs",
                        marker=dict(color=BLUE, size=6, opacity=0.6),
                        hovertemplate="Model %{x:.2f} %<br>Linear fit %{y:.2f} %<extra></extra>")
        fig.update_layout(xaxis_title="EE from the model (%)", yaxis_title="EE from the linear regression (%)")
        show(fig, height=360)
    with st.expander("All runs"):
        table(df.rename(columns={**{v: an.label(v) for v in factors}, "ee": "EE (%)"}), height=300)
    st.download_button("Download runs (CSV)", csv_bytes(df), "leepo_screening.csv", "text/csv")


def tab_solve(f: Formulation, r) -> None:
    st.markdown(
        "Find the value of **one** input that makes the model give a chosen EE. Use it to "
        "**design** (what size or lipid concentration do I need?) or to **calibrate** (which "
        "molecular area, defect fraction or aspect ratio would explain the EE I measured?).")
    opts = variable_options(f)
    c1, c2, c3, c4 = st.columns([1, 2, 1, 1])
    target = c1.number_input("Target EE (%)", min_value=0.01, max_value=100.0,
                             value=float(st.session_state.get("ui_measured") or 50.0), step=1.0,
                             key="ui_target")
    var = c2.selectbox("Adjust", opts, index=opts.index("lipid_conc"), format_func=an.label,
                       key="ui_solve_var")
    lo0, hi0 = an.VARIABLES[var][2]
    lo = c3.number_input("Search from", value=float(lo0), key=f"ui_solve_lo_{var}", format="%.4g")
    hi = c4.number_input("to", value=float(hi0), key=f"ui_solve_hi_{var}", format="%.4g")
    hold_cv = st.checkbox("Keep SD / mean constant when the mean size changes", value=True,
                          key="ui_solve_hold")
    st.caption(f"Current value: {an.label(var)} = {an.get_value(f, var):.5g} → EE {r.ee:.2f} %")
    if st.button("Solve", type="primary", key="ui_solve_go"):
        try:
            sol = an.solve_for(f, var, target, (lo, hi), hold_cv)
            st.session_state["ui_solution"] = sol.formulation.to_dict()
            st.session_state["ui_solution_text"] = (fkey(f), (var, sol.value, sol.ee))
        except ValueError as exc:
            st.session_state.pop("ui_solution", None)
            st.session_state.pop("ui_solution_text", None)
            st.error(str(exc))
    saved = stored("ui_solution_text", f)
    if saved is not None:
        v, value, ee = saved
        solved = predict(Formulation.from_dict(st.session_state["ui_solution"]))
        c1, c2, c3 = st.columns(3)
        c1.metric(an.label(v), f"{value:.5g}")
        c2.metric("Predicted EE", f"{ee:.3f} %")
        c3.metric("Vesicle volume fraction", f"{solved.vesicle_volume_fraction:.1%}")
        for w in solved.warnings:
            st.warning(w)
        st.button("Use this solution as the current formulation", on_click=cb_apply_solution)


def tab_uncertainty(f: Formulation, r) -> None:
    st.markdown(
        "Every input is measured with some error. Enter the standard deviation of each input "
        "(0 = exactly known); LEEPO draws random formulations within those errors and shows the "
        "resulting spread of the predicted EE.")
    rows = []
    guess = {"mean_size": 0.03, "cv": 0.10, "bilayer_thickness": 0.05, "lipid_area": 0.015,
             "lipid_conc": 0.03}
    for v in variable_options(f):
        value = an.get_value(f, v)
        rows.append({"Input": an.label(v), "Value": value, "SD": round(value * guess.get(v, 0.0), 6),
                     "_var": v})
    edited = st.data_editor(
        pd.DataFrame(rows), hide_index=True, width="stretch", key=f"ui_unc_{fkey(f)}",
        column_config={"_var": None, "Input": st.column_config.TextColumn(disabled=True),
                       "Value": st.column_config.NumberColumn(disabled=True, format="%.5g"),
                       "SD": st.column_config.NumberColumn(min_value=0.0, format="%.5g")})
    c1, c2 = st.columns(2)
    n = c1.number_input("Number of random draws", min_value=100, max_value=50000, value=2000,
                        step=500, key="ui_unc_n")
    seed = c2.number_input("Random seed", min_value=0, value=0, step=1, key="ui_unc_seed")
    if st.button("Run", type="primary", key="ui_unc_go"):
        sds = {row["_var"]: row["SD"] for _, row in edited.iterrows() if row["SD"] and row["SD"] > 0}
        if not sds:
            st.error("Enter a standard deviation for at least one input.")
        else:
            with st.spinner("Sampling..."):
                st.session_state["ui_unc_result"] = (fkey(f), an.monte_carlo(f, sds, int(n), int(seed)))
    samples = stored("ui_unc_result", f)
    if samples is None:
        return
    s = an.summarize_samples(samples["ee"])
    c = st.columns(4)
    c[0].metric("Median EE", f"{s['median']:.2f} %")
    c[1].metric("95 % interval", f"{s['p2.5']:.2f} – {s['p97.5']:.2f} %")
    c[2].metric("Mean ± SD", f"{s['mean']:.2f} ± {s['sd']:.2f} %")
    c[3].metric("Draws", f"{s['n']:,}")
    fig = go.Figure(go.Histogram(x=samples["ee"], nbinsx=50, marker_color=BLUE,
                                 marker_line=dict(color="white", width=1),
                                 hovertemplate="EE %{x} %<br>%{y} draws<extra></extra>"))
    for value, text in ((s["p2.5"], "2.5 %"), (s["median"], "median"), (s["p97.5"], "97.5 %")):
        fig.add_vline(x=value, line_color=ORANGE, line_width=2, line_dash="dash",
                      annotation_text=text, annotation_position="top")
    fig.update_layout(xaxis_title="Predicted EE (%)", yaxis_title="Number of draws", showlegend=False)
    show(fig)
    varied = [c_ for c_ in samples.columns if c_ != "ee"]
    if len(varied) > 1:
        corr = samples[varied].corrwith(samples["ee"]) ** 2
        share = (corr / corr.sum()).sort_values(ascending=False)
        st.caption("Approximate share of the EE uncertainty due to each input: "
                   + "; ".join(f"{an.label(v, False)} {p:.0%}" for v, p in share.items()))
    st.download_button("Download draws (CSV)", csv_bytes(samples), "leepo_uncertainty.csv", "text/csv")


def tab_batch(f: Formulation) -> None:
    st.markdown(
        "Predict many formulations at once and, if you have measured values, see how well the "
        "model agrees. Columns that are missing from the table take the value currently set in "
        "the sidebar (shape, lamellarity, weighting … included).")
    c1, c2, c3 = st.columns([2, 3, 2])
    source = c1.radio("Data", ["Published data sets", "Upload a CSV file"], horizontal=True,
                      key="ui_batch_src")
    cv = c3.number_input("SD / mean where no size SD is given", min_value=0.0,
                         max_value=2.0, value=0.20, step=0.05, key="ui_batch_cv")
    if source == "Published data sets":
        name = c2.selectbox("Data set", list(data.DATASETS), key="ui_batch_ds")
        tbl = data.DATASETS[name]()
        st.caption(data.CITATION)
    else:
        template = pd.DataFrame({"mean_size": [150.0, 120.0], "size_sd": [30.0, 20.0],
                                 "lipid_conc": [100.0, 60.0], "lipid_area": [0.40, 0.40],
                                 "bilayer_thickness": [5.1, 5.1], "experimental_ee": [25.0, None]})
        c2.download_button("Download a template (CSV)", csv_bytes(template),
                           "leepo_batch_template.csv", "text/csv")
        st.caption("Column names: any of " + ", ".join(
            f"`{c}`" for c in ("mean_size", "size_sd", "lipid_conc", "lipid_area",
                               "bilayer_thickness", "aspect_ratio", "shape", "lamellarity",
                               "solute_radius", "…"))
                   + "; optional `experimental_ee` and `experimental_sd`. Units: nm, mM, nm², %.")
        up = st.file_uploader("CSV file", type="csv", key="ui_batch_up")
        if up is None:
            return
        try:
            tbl = pd.read_csv(io.BytesIO(up.getvalue()))
        except Exception as exc:  # noqa: BLE001 - any parse failure is reported to the user
            st.error(f"Could not read the file: {exc}")
            return
    try:
        out = an.batch_predict(tbl, f, cv)
    except ValueError as exc:
        st.error(str(exc))
        return
    lead = [c_ for c_ in ("predicted_ee", "experimental_ee", "difference") if c_ in out.columns]
    out = out[lead + [c_ for c_ in out.columns if c_ not in lead]]
    table(out, height=min(420, 60 + 35 * len(out)))
    st.download_button("Download predictions (CSV)", csv_bytes(out), "leepo_batch.csv", "text/csv")
    if "experimental_ee" not in out.columns:
        return
    stats = an.agreement(out["predicted_ee"], out["experimental_ee"])
    if stats["n"] < 2:
        return
    with st.expander("Calibrate one input to these measurements"):
        st.caption("Finds the single value of one input, shared by every row, that brings the "
                   "predictions closest to the measured EE (least squares). A column of that "
                   "input in the table is ignored.")
        opts = variable_options(f, include=("lipid_area", "bilayer_thickness", "cv", "aspect_ratio",
                                            "defect_fraction", "solute_radius", "outer_layer"))
        c1, c2, c3 = st.columns([2, 1, 1])
        cvar = c1.selectbox("Input to fit", opts, format_func=an.label, key="ui_cal_var")
        b0, b1 = an.VARIABLES[cvar][2]
        clo = c2.number_input("Search from", value=float(b0), key=f"ui_cal_lo_{cvar}", format="%.4g")
        chi = c3.number_input("to", value=float(b1), key=f"ui_cal_hi_{cvar}", format="%.4g")
        if st.button("Fit", key="ui_cal_go"):
            try:
                with st.spinner("Fitting..."):
                    cal = an.calibrate(tbl, f, cvar, (clo, chi), cv)
                c1, c2, c3 = st.columns(3)
                c1.metric(f"Fitted {an.label(cvar)}", f"{cal.value:.5g}")
                c2.metric("RMSE before", f"{cal.rmse_before:.2f} points")
                c3.metric("RMSE after", f"{cal.rmse_after:.2f} points")
                at_edge = min(abs(cal.value - clo), abs(cal.value - chi)) < 1e-3 * (chi - clo)
                if at_edge:
                    st.warning("The best value lies at the edge of the search range; this input "
                               "alone may not explain the measurements.")
                st.button(f"Use {cal.value:.5g} as the current value", on_click=cb_set_variable,
                          args=(cvar, cal.value), key="ui_cal_apply")
            except ValueError as exc:
                st.error(str(exc))
    c = st.columns(4)
    c[0].metric("Formulations compared", stats["n"])
    c[1].metric("R²", f"{stats['r_squared']:.3f}" if "r_squared" in stats else "–")
    c[2].metric("RMSE", f"{stats['rmse']:.2f} points")
    c[3].metric("Mean (measured − predicted)", f"{stats['bias']:+.2f} points")
    ok = out.dropna(subset=["predicted_ee", "experimental_ee"])
    top = float(max(ok["predicted_ee"].max(), ok["experimental_ee"].max())) * 1.08
    fig = go.Figure()
    fig.add_scatter(x=[0, top], y=[0, top], mode="lines", name="Perfect agreement",
                    line=dict(color=GREY, width=1, dash="dash"), hoverinfo="skip")
    err = dict(type="data", array=ok["experimental_sd"], color=GREY, thickness=1) \
        if "experimental_sd" in ok.columns else None
    fig.add_scatter(x=ok["predicted_ee"], y=ok["experimental_ee"], mode="markers", name="Formulations",
                    error_y=err, marker=dict(color=BLUE, size=10, line=dict(color="white", width=2)),
                    hovertemplate="Predicted %{x:.2f} %<br>Measured %{y:.2f} %<extra></extra>")
    fig.update_layout(xaxis_title="Predicted EE (%)", yaxis_title="Measured EE (%)")
    show(fig, height=440)


def ref_xu() -> None:
    st.caption("Values transcribed from: " + data.CITATION)
    st.subheader("Bilayer thickness")
    thick = data.bilayer_thickness()
    table(thick.rename(columns={"lipid": "Lipid", "chain_carbons": "Chain carbons", "tm_celsius": "Tm (°C)",
                                "thickness_nm": "Thickness (nm)", "plus_minus_nm": "± (nm)",
                                "method": "Method", "condition": "Condition", "source": "Source"}),
          height=300)
    c1, c2 = st.columns([3, 1], vertical_alignment="bottom")
    i = c1.selectbox("Use a thickness from the table", range(len(thick)), key="ui_ref_thick",
                     format_func=lambda k: f"{thick.lipid[k]} · {thick.thickness_nm[k]} nm · "
                                           f"{thick.method[k]} {thick.condition[k]}")
    c2.button("Set bilayer thickness", on_click=cb_set, width="stretch",
              kwargs={"f_bilayer_thickness": float(thick.thickness_nm[i])})
    st.caption("For mixtures the paper used the thickness of the main lipid; the EE is only "
               "weakly sensitive to it.")

    st.subheader("Lipid molecular area (Langmuir trough, 25 °C)")
    area = data.molecular_area()
    table(area.rename(columns={"sample": "Lipid sample", "medium": "Sub-phase (medium)",
                               "area_A2": "Area (Å²)", "area_nm2": "Area (nm²)",
                               "plus_minus_A2": "± (Å²)"}), height=300)
    c1, c2 = st.columns([3, 1], vertical_alignment="bottom")
    j = c1.selectbox("Use an area from the table", range(len(area)), key="ui_ref_area",
                     format_func=lambda k: f"{area['sample'][k]} · {area.medium[k]} · "
                                           f"{area.area_nm2[k]:.4f} nm²")
    c2.button("Set molecular area", on_click=cb_set, width="stretch",
              kwargs={"f_lipid_area": float(area.area_nm2[j])})

    st.subheader("Mean area of a lipid mixture (ideal mixing)")
    st.caption("Mole-fraction-weighted average of the single-lipid areas. Real mixtures pack "
               "tighter, especially with cholesterol: the 6:3:2 DSPC:cholesterol:DPTAP mixture "
               "measured 0.398 nm² in HEPES against 0.491 nm² from ideal mixing. Treat the result "
               "as an upper estimate and prefer a measured value.")
    mix = st.data_editor(
        pd.DataFrame({"Component": ["DSPC", "Cholesterol", "DPTAP"], "Molar ratio": [6.0, 3.0, 2.0],
                      "Area (nm²)": [0.5115, 0.3985, 0.5704]}),
        num_rows="dynamic", hide_index=True, width="stretch", key="ui_mix")
    try:
        ideal = data.ideal_mixing_area(
            zip(mix["Molar ratio"].fillna(0), mix["Area (nm²)"].fillna(0)))
        c1, c2, c3 = st.columns([1, 1, 1], vertical_alignment="bottom")
        factor = c1.number_input("Condensing factor", min_value=0.3, max_value=1.2, value=1.0,
                                 step=0.01, key="ui_mix_factor",
                                 help="Multiply the ideal value to account for tighter packing "
                                      "(0.81 reproduces the measured 6:3:2 mixture).")
        c2.metric("Mean area", f"{ideal * factor:.4f} nm²")
        c3.button("Set molecular area ", on_click=cb_set, width="stretch",
                  kwargs={"f_lipid_area": float(round(ideal * factor, 4))})
    except (ValueError, TypeError) as exc:
        st.error(str(exc))


def source_caption(keys) -> None:
    """List the citations behind a table."""
    lines = []
    for key in dict.fromkeys(k for k in keys if k):
        src = lib.SOURCES[key]
        link = f"https://doi.org/{src['doi']}" if src["doi"] else src["url"]
        lines.append(f"- **{key}** — {src['citation']} [link]({link})")
    st.markdown("\n".join(lines))


BASIS_HELP = ("How the value was checked: primary = read in the original paper; manuscript = "
              "accepted-manuscript version of the original paper; abstract = abstract only; "
              "secondary = quoted by a later paper; vendor = supplier or database page; "
              "derived = calculated from a value in the source.")


def ref_builder() -> None:
    st.markdown(
        "Enter the lipid composition and the temperature of your sample. LEEPO looks up each "
        "lipid's molecular weight and its measured bilayer area and thickness in the phase it "
        "is in at that temperature, and averages them by mole fraction.")
    st.info(
        "Areas of fluid bilayers measured by scattering (0.60–0.72 nm²) are much larger than the "
        "Langmuir-trough areas (0.38–0.40 nm²) with which Xu et al. validated the model, and the "
        "predicted EE is proportional to the area. If you have a measured EE for a similar "
        "formulation, calibrate the area against it (*Solve & calibrate* or *Batch & validation*).")
    names = list(lib.lipids()["lipid"])
    start = pd.DataFrame({"Lipid": ["POPC", "Cholesterol"], "Molar ratio": [70.0, 30.0]})
    edited = st.data_editor(
        start, num_rows="dynamic", hide_index=True, width="stretch", key="ui_builder",
        column_config={"Lipid": st.column_config.SelectboxColumn(options=names, required=True),
                       "Molar ratio": st.column_config.NumberColumn(min_value=0.0, format="%.4g")})
    c1, c2 = st.columns(2)
    temp = c1.number_input("Temperature (°C)", min_value=-10.0, max_value=90.0, value=25.0,
                           step=1.0, key="ui_builder_temp")
    factor = c2.number_input("Condensing factor on the mean area", min_value=0.3, max_value=1.2,
                             value=1.0, step=0.01, key="ui_builder_factor",
                             help="Optional. Multiplies the ideal-mixing area to allow for the "
                                  "tighter packing of real mixtures.")
    try:
        mix = lib.mixture(zip(edited["Lipid"].fillna(""), edited["Molar ratio"].fillna(0)), temp)
    except (ValueError, TypeError) as exc:
        st.error(str(exc))
        return
    area = mix["mean_area_nm2"] * factor if mix["mean_area_nm2"] else None
    thick = mix["mean_thickness_nm"]
    c = st.columns(4)
    c[0].metric("Mean molecular weight", f"{mix['mean_mw']:.1f} g/mol")
    c[1].metric("Mean area per molecule", f"{area:.4f} nm²" if area else "–")
    c[2].metric("Mean bilayer thickness", f"{thick:.2f} nm" if thick else "–")
    c[3].metric("Net charge per molecule", f"{mix['net_charge']:+.3f}")
    comp = mix["components"].rename(columns={
        "lipid": "Lipid", "mole_fraction": "Mole fraction", "mw": "MW (g/mol)",
        "tm_celsius": "Tm (°C)", "area_nm2": "Area (nm²)", "thickness_nm": "Thickness (nm)",
        "phase": "Phase of the data", "source": "Source", "note": "Note"})
    table(comp.style.format({"Mole fraction": "{:.3f}", "MW (g/mol)": "{:.1f}", "Tm (°C)": "{:g}",
                             "Area (nm²)": "{:.4f}", "Thickness (nm)": "{:.2f}"}, na_rep="–"))
    for note in mix["notes"]:
        st.warning(note)
    c = st.columns(3)
    c[0].button("Use this area", on_click=cb_set, width="stretch", disabled=not area,
                kwargs={"f_lipid_area": float(round(area, 4))} if area else {})
    c[1].button("Use this thickness", on_click=cb_set, width="stretch", disabled=not thick,
                kwargs={"f_bilayer_thickness": float(round(thick, 2))} if thick else {})
    c[2].button("Use this molecular weight", on_click=cb_set, width="stretch",
                kwargs={"ui_lipid_mw": float(round(mix["mean_mw"], 1)),
                        "ui_pay_lipid_mw": float(round(mix["mean_mw"], 1))},
                help="For the mg/mL concentration unit and the drug-to-lipid weight ratio.")
    with st.expander("Sources used"):
        source_caption(["AVANTI", "AVANTI-TM", *mix["components"]["source"]])


def ref_lipids() -> None:
    df = lib.lipids()
    table(df.rename(columns={"lipid": "Lipid", "name": "Name", "mw": "MW (g/mol)", "form": "Form",
                             "tm_celsius": "Tm (°C)", "charge": "Charge at pH 7.4",
                             "tm_source": "Tm source", "mw_source": "MW source"}), height=480)
    st.caption("Molecular weights are the supplier's formula weights for the form stated. Tm is "
               "the main (gel to fluid) transition. The charge is assigned from the head group. "
               "A blank Tm means none was found in a citable source.")
    source_caption(["AVANTI", *df["tm_source"]])


def ref_structures() -> None:
    df = lib.structures()
    pick = st.multiselect("Show lipids", sorted(df["lipid"].unique()), key="ui_struct_filter",
                          placeholder="All lipids")
    view = df[df["lipid"].isin(pick)] if pick else df
    table(view.rename(columns={
        "lipid": "Lipid", "temperature": "T (°C)", "phase": "Phase", "area_A2": "Area (Å²)",
        "area_nm2": "Area (nm²)", "d_b_A": "D_B (Å)", "thickness_nm": "Thickness D_B (nm)",
        "d_hh_A": "D_HH (Å)", "d_2c_A": "2D_C (Å)", "method": "Method", "source": "Source",
        "basis": "Checked as"}), height=420,
          column_config={"Checked as": st.column_config.TextColumn(help=BASIS_HELP)})
    st.caption("Fully hydrated bilayers. D_B = Luzzati thickness (2 × lipid volume ÷ area), the "
               "value to use as bilayer thickness in the model; D_HH = head-to-head distance; "
               "2D_C = hydrocarbon thickness. Stated uncertainty of the joint-refinement values "
               "is about 2 %.")
    usable = view.reset_index(drop=True)
    c1, c2 = st.columns([3, 1], vertical_alignment="bottom")
    i = c1.selectbox("Use a row", range(len(usable)), key=f"ui_struct_row_{len(usable)}",
                     format_func=lambda k: f"{usable.lipid[k]} · {usable.temperature[k]:g} °C · "
                                           f"{usable.phase[k]} · {usable.area_nm2[k]:.3f} nm²")
    values = {"f_lipid_area": float(usable.area_nm2[i])}
    if pd.notna(usable.thickness_nm[i]):
        values["f_bilayer_thickness"] = float(usable.thickness_nm[i])
    c2.button("Set area and thickness", on_click=cb_set, kwargs=values, width="stretch")
    source_caption(view["source"])


def ref_solutes() -> None:
    df = lib.solutes()
    table(df.rename(columns={"solute": "Solute", "mw": "MW (g/mol)",
                             "radius_nm": "Hydrodynamic radius (nm)",
                             "radius_method": "How the radius was obtained", "source": "Source",
                             "basis": "Checked as"}), height=420,
          column_config={"Checked as": st.column_config.TextColumn(help=BASIS_HELP)})
    st.caption("A blank radius means no measured value was found; small drugs can be treated as "
               "radius 0. The radius matters for proteins and polymers, which are kept away from "
               "the membrane by their own size.")
    c1, c2 = st.columns([3, 1], vertical_alignment="bottom")
    i = c1.selectbox("Use a solute", range(len(df)), key="ui_solute_row",
                     format_func=lambda k: df.solute[k])
    radius = df.radius_nm[i]
    c2.button("Set radius and MW", on_click=cb_set, width="stretch",
              kwargs={"f_solute_radius": float(radius) if pd.notna(radius) else 0.0,
                      "ui_pay_drug_mw": float(df.mw[i])},
              help="Sets the solute radius in the sidebar and the drug MW in the payload section.")
    source_caption(df["source"])


def ref_peg() -> None:
    df = lib.peg_layers()
    table(df.rename(columns={"peg_mw": "PEG molecular weight", "layer_nm": "Layer thickness (nm)",
                             "qualifier": "", "source": "Source", "basis": "Checked as"}))
    st.caption(lib.PEG_NOTE + " Treat these as upper limits for the outer-layer input.")
    c1, c2 = st.columns([3, 1], vertical_alignment="bottom")
    i = c1.selectbox("Use a PEG layer", range(len(df)), key="ui_peg_row",
                     format_func=lambda k: f"PEG {df.peg_mw[k]} · {df.qualifier[k]} {df.layer_nm[k]} nm")
    c2.button("Set outer layer", on_click=cb_set, width="stretch",
              kwargs={"f_outer_layer": float(df.layer_nm[i])})
    source_caption(df["source"])


def tab_reference() -> None:
    st.caption("Every value here was read in the cited source; nothing is estimated by LEEPO. "
               "Gaps are left blank rather than filled.")
    sub = st.tabs(["Composition builder", "Bilayer structure", "Lipids", "Solutes", "PEG layers",
                   "Xu et al. 2012 tables", "All sources"])
    with sub[0]:
        ref_builder()
    with sub[1]:
        ref_structures()
    with sub[2]:
        ref_lipids()
    with sub[3]:
        ref_solutes()
    with sub[4]:
        ref_peg()
    with sub[5]:
        ref_xu()
    with sub[6]:
        src = lib.sources()
        src["link"] = [f"https://doi.org/{d}" if d else u for d, u in zip(src["doi"], src["url"])]
        table(src[["key", "citation", "link"]].rename(columns={"key": "Key", "citation": "Citation",
                                                              "link": "Link"}),
              column_config={"Link": st.column_config.LinkColumn()}, height=600)


def tab_about() -> None:
    st.markdown(r"""
### What LEEPO calculates

A hydrophilic drug that does not interact with the membrane is, after passive loading, at the
same concentration inside and outside the vesicles. Its encapsulation efficiency is therefore
simply the fraction of the sample volume that is enclosed by vesicles. The amount of lipid
decides how many vesicles of the measured sizes can be built (Xu, Khan & Burgess, 2012):

| | |
|---|---|
| Lipid molecules in a vesicle of radius $r$ | $k = \dfrac{A_\text{outer}+A_\text{inner}}{a} = \dfrac{4\pi\,[r^2+(r-d)^2]}{a}$ |
| Number of vesicles | $m = \dfrac{c\,V\,N_A}{\sum_i k_i P_i}$ |
| Internal volume | $V_\text{in} = m \sum_i P_i\,\tfrac{4}{3}\pi\,(r_i-d)^3$ |
| Encapsulation efficiency | $EE\% = 100\,V_\text{in}/V$ |

$a$ = area per lipid, $d$ = bilayer thickness, $c$ = lipid concentration, $P_i$ = number
fraction of vesicles of size $i$.

### Assumptions
1. Vesicles are closed shells of constant membrane thickness.
2. The drug is water-soluble and equally concentrated inside and outside.
3. No drug–lipid interaction (no binding, no partitioning into the bilayer).
4. All lipid is in vesicles of the measured size distribution.

If your measured EE is clearly **above** the prediction, assumption 3 is the usual suspect;
if it is clearly **below**, look at lamellarity, shape, lipid loss or the size weighting.

### What this version adds to the published model
- **Ellipsoidal vesicles** – prolate or oblate, with a fixed or distributed aspect ratio and
  any mixture with spheres. Surface area and hydrodynamic radius are exact; the inner
  membrane surface is the true parallel surface (Steiner formulas), not a rescaled ellipsoid.
  For the same lipid an ellipsoid encloses less volume than a sphere. The predicted EE is
  lower when the measured size is the hydrodynamic, equal-volume, equal-area or longest
  dimension, and higher when it is the shortest dimension (the vesicle is then larger).
- **Size distributions** – the paper's log-normal convention, an exact log-normal, normal,
  monodisperse, or your own measured histogram; width as SD, PDI or CV.
- **Size weighting** – DLS intensity or volume distributions are converted to the
  number distribution the model needs.
- **Multilamellar vesicles**, an **outer PEG/hydration layer**, **excluded volume for large
  solutes**, and the choice of EE basis.
- **Bilayer defects** – an empirical option: a fraction of vesicles with a thinner bilayer.
- **Bimodal samples** and **dilution after vesicle formation** (e.g. reverse-phase evaporation).
- **Physical-limit check** – warns when the predicted vesicles would not fit in the sample, and
  reports the highest EE that adding lipid can reach.
- **Literature library** – measured areas, thicknesses, molecular weights, transition
  temperatures, solute radii and PEG-layer thicknesses, each with its source, and a
  composition builder that turns a lipid recipe into model inputs.
- **Scenario comparison**, calibration against a set of measurements, and the share of
  vesicles that carry no drug molecule (important for dilute proteins).
- Sensitivity analysis, factorial screening with ANOVA, solving for a target EE,
  uncertainty propagation and batch validation against measurements.

With default options the results equal those of the paper and its spreadsheet.

### Reference
Xu X., Khan M.A., Burgess D.J. *Predicting hydrophilic drug encapsulation inside unilamellar
liposomes.* Int. J. Pharm. 423 (2012) 410–418. [doi:10.1016/j.ijpharm.2011.12.019](https://doi.org/10.1016/j.ijpharm.2011.12.019)

LEEPO is free software (GPL-3.0). It is a research tool: check predictions against experiments
before relying on them.
""")


# -------------------------------------------------------------------------------- main
def main() -> None:
    st.markdown(STYLE, unsafe_allow_html=True)
    init_state()
    try:
        f = sidebar()
        r = predict(f)
    except ValueError as exc:
        st.error(f"These inputs cannot be calculated: {exc}")
        st.stop()

    st.session_state["ui_current"] = f.to_dict()
    st.session_state.setdefault("ui_scenarios", {})
    status_line(f, r)
    tabs = st.tabs(["Prediction", "Compare scenarios", "Sensitivity", "Factorial screening",
                    "Solve & calibrate", "Uncertainty", "Batch & validation", "Reference data",
                    "About the model"])
    with tabs[0]:
        tab_prediction(f, r)
    with tabs[1]:
        tab_compare(f, r)
    with tabs[2]:
        tab_sensitivity(f, r)
    with tabs[3]:
        tab_screening(f)
    with tabs[4]:
        tab_solve(f, r)
    with tabs[5]:
        tab_uncertainty(f, r)
    with tabs[6]:
        tab_batch(f)
    with tabs[7]:
        tab_reference()
    with tabs[8]:
        tab_about()


main()
