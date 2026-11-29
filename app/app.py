"""EB205 cabin noise - team tool.

Run from the repository folder:   python -m streamlit run app/app.py
The physics is in the `cabinsim` package; this file only builds the page.

Layout: one simple page. At the top pick the variants and press Run; the results (summary cards,
table, TL, loudness and SIL graphs with PNG downloads) follow. Everything else (materials, wall
build-ups, model settings, validation, detailed results) sits in the collapsed sections below.
"""
from __future__ import annotations

import io
import json
import sys
import zipfile
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import streamlit as st

sys.path.insert(0, str(Path(__file__).parent))                   # so `import controls` works
import controls  # noqa: E402

from cabinsim import plots  # noqa: E402
from cabinsim.auralisation import common_gain, synthesise, wav_bytes  # noqa: E402
from cabinsim.config_writer import config_zip_bytes  # noqa: E402
from cabinsim.export import json_text, spectra_csv_text, spectra_table, summary_csv_text  # noqa: E402
from cabinsim.params import SECTIONS, Params, load_params  # noqa: E402
from cabinsim.pipeline import run  # noqa: E402
from cabinsim.scenario import apply_scenario  # noqa: E402
from materials_page import materials_page  # noqa: E402
from validation_page import measurement_comparison, validation_page  # noqa: E402

st.set_page_config(page_title="EB205 Quiet Cabin", layout="wide", initial_sidebar_state="collapsed")
st.markdown("""<style>
.block-container {max-width: 1280px; padding-top: 2rem;}
div[data-testid="stMetricValue"] {font-size: 1.6rem;}
</style>""", unsafe_allow_html=True)

SHORT = {   # one line per variant for the cards (falls back to the YAML label)
    "V0_bare": "Bare 4 mm CFRP shell, nothing behind it. The reference.",
    "V1_passive": "Damping on the skin, glass-wool blanket and a trim panel with a septum.",
    "V2_amm_mpp": "V1 plus an acoustic metamaterial on the trim and a micro-perforated trim face.",
    "V3_active_trim": "V2 with an active trim panel: piezo actuators and error microphones (FxLMS).",
    "V3_1_anc": "V2 plus headrest loudspeakers that cancel noise at the head (FxLMS).",
}


@st.cache_resource
def default_params() -> Params:
    return load_params()


@st.cache_data(show_spinner=False, max_entries=8)
def run_model(key: str, fast: bool, _params: Params) -> dict:
    """Cached by `key` (JSON of all inputs), so the same inputs never run twice."""
    log_area = st.empty()
    result = run(_params, fast=fast, log=lambda message: log_area.caption(message))
    log_area.empty()
    return result


def params_key(params: Params) -> str:
    sections = {name: getattr(params, name) for name in SECTIONS}
    return json.dumps(sections, sort_keys=True, default=str)


def png_bytes(figure) -> bytes:
    buffer = io.BytesIO()
    figure.savefig(buffer, dpi=160, format="png")
    return buffer.getvalue()


def figure_block(figure, filename: str, caption: str | None = None) -> None:
    """Show a figure with a PNG download button under it."""
    st.pyplot(figure, clear_figure=False)
    data = png_bytes(figure)
    plt.close(figure)
    if caption:
        st.caption(caption)
    st.download_button("Download PNG", data, f"{filename}.png", "image/png", key=f"png:{filename}")


def show(figure) -> None:
    st.pyplot(figure, clear_figure=True)
    plt.close(figure)


# ================================================================== header and run controls
params = default_params().copy()
tags = controls.tag_lookup(params)
all_names = list(params.solutions)

st.title("A quieter VIP cabin for the Boeing 787-9")
st.markdown("Engine and boundary-layer noise reach the cabin through the sidewall. Pick the variants to compare "
            "and press **Run**. The results are at the passenger's head (window seat, engine side, cruise at 36 000 ft).")

with st.container(border=True):
    st.markdown("**1 · Variants to compare**")
    cards = st.columns(len(all_names))
    chosen = []
    for column, name in zip(cards, all_names):
        with column:
            if st.checkbox(params.solutions[name]["label"], value=True, key=f"use:{name}"):
                chosen.append(name)
            st.caption(SHORT.get(name, params.solutions[name].get("description", "")))
    st.markdown("**2 · Settings**")
    left, middle, right = st.columns([2, 2, 1])
    scenario = left.radio("Assumptions", ["full", "report"], horizontal=True,
                          format_func=lambda s: "Full model" if s == "full" else "As in the report",
                          help="As in the report: no boundary-layer noise, one engine, no reflections in the cabin, "
                               "ear 1.0 m from the wall (technical report, Table 2).")
    accuracy = middle.radio("Accuracy", ["quick", "accurate"], horizontal=True,
                            format_func=lambda s: "Quick (about 1 min)" if s == "quick" else "Accurate (about 3 min)")
    run_clicked = right.button("Run", type="primary", width="stretch")
results_area = st.container()

# ================================================================== advanced inputs (applied before the run)
st.divider()
with st.expander("Advanced: materials, wall build-ups and model settings"):
    adv = st.tabs(["Materials", "Wall build-ups", "Model settings"])
    with adv[0]:
        materials_page(params)
    with adv[1]:
        st.markdown("The layers of each variant. Copy one into a new variant at the bottom.")
        all_names = controls.solutions_editor(params)
    with adv[2]:
        st.caption("Values start from the YAML config; hover the (?) to see each value's source.")
        controls.flight_controls(params, tags)
        controls.engine_controls(params, tags)
        controls.fuselage_controls(params, tags)
        controls.tbl_and_bridge_controls(params, tags)
        controls.piezo_controls(params, tags)
        controls.active_controls(params, tags)
with st.expander("Validation: formula checks and unit tests"):
    comparison_slot = validation_page(params, params_key(params))

model_params = apply_scenario(params, scenario)
model_params.solutions = {n: s for n, s in model_params.solutions.items() if n in chosen or n not in SHORT}
fast = accuracy == "quick"
if run_clicked:
    if not model_params.solutions:
        results_area.error("Tick at least one variant.")
    else:
        with results_area, st.spinner("Running the model..."):
            st.session_state["results"] = run_model(params_key(model_params) + str(fast), fast, model_params)
            st.session_state["run_params"] = model_params
            st.session_state["run_info"] = (scenario, accuracy)

results = st.session_state.get("results")
with comparison_slot:
    measurement_comparison(results)

# ================================================================== results
with results_area:
    if results is None:
        st.info("Tick the variants and press **Run**.")
        st.stop()
    run_params: Params = st.session_state["run_params"]
    run_scenario, run_accuracy = st.session_state.get("run_info", ("full", "quick"))
    names = list(results["solutions"])
    colors = plots.solution_colors(results, order=all_names + [n for n in names if n not in all_names])
    if params_key(model_params) != params_key(run_params):
        st.warning("You changed something since the last run. Press **Run** to update the results.")

    st.subheader("Results")
    st.caption(f"{'Full model' if run_scenario == 'full' else 'Report assumptions'} · "
               f"{'quick' if run_accuracy == 'quick' else 'accurate'} run. Differences between variants are more "
               "reliable than absolute levels.")

    # ---------------------------------------------------------- one card per variant
    reference = results["solutions"].get("V1_passive") or results["solutions"][names[0]]
    cards = st.columns(len(names))
    for column, name in zip(cards, names):
        solution = results["solutions"][name]
        head = solution["head"]
        anc = solution.get("active_trim_result")
        shown = anc["head_with_anc_and_broadband"] if anc else head
        with column.container(border=True):
            st.markdown(f"**{solution['label']}**" + (" · control on" if anc else ""))
            delta = None if solution is reference else f"{shown['sil_db'] - reference['head']['sil_db']:+.1f} dB vs V1"
            st.metric("SIL", f"{shown['sil_db']:.1f} dB", delta=delta, delta_color="inverse")
            st.markdown(f"{shown['dba']:.1f} dB(A) · {shown.get('loudness_sone', float('nan')):.1f} sone  \n"
                        f"SIL3 {shown.get('sil3_db', float('nan')):.1f} dB · +{solution['added_mass_kg_m2']:.2f} kg/m²")

    # ---------------------------------------------------------- plain table
    rows = []
    for name in names:
        solution = results["solutions"][name]
        head = solution["head"]
        anc = solution.get("active_trim_result")
        on = anc["head_with_anc_and_broadband"] if anc else None
        rows.append({
            "Variant": solution["label"],
            "SIL (dB)": head["sil_db"],
            "SIL3 (dB)": head.get("sil3_db", np.nan),
            "dB(A)": head["dba"],
            "Loudness (sone)": head.get("loudness_sone", np.nan),
            "NC": head.get("nc"),
            "Added mass (kg/m²)": solution["added_mass_kg_m2"],
            "Control on: SIL (dB)": on["sil_db"] if on else np.nan,
            "Control on: dB(A)": on["dba"] if on else np.nan,
            "Control on: sone": on.get("loudness_sone", np.nan) if on else np.nan,
        })
    def cell(value):
        if value is None or (isinstance(value, float) and not np.isfinite(value)):
            return "–"
        return f"{value:.1f}" if isinstance(value, (float, np.floating)) else str(value)
    table = pd.DataFrame([{k: (v if k == "Variant" else cell(v)) for k, v in row.items()} for row in rows]).set_index("Variant")
    st.dataframe(table, width="stretch")
    low, high = results["cabin"]["sil_target_db"]
    st.caption(f"SIL = mean of the 500–4000 Hz octaves; SIL3 = 1–4 kHz (used in the cabin literature). "
               f"VIP target in our report: {low:.0f}–{high:.0f} dB SIL. Loudness after ISO 532-1.")

    # ---------------------------------------------------------- graphs
    st.subheader("Graphs")
    g1, g2 = st.columns(2)
    with g1:
        figure_block(plots.transmission_loss_figure(results, colors=colors), "transmission_loss",
                     "Transmission loss: how much the wall stops (higher is better).")
    with g2:
        figure_block(plots.loudness_figure(results, colors=colors), "loudness",
                     "Loudness at the head. Hatched = active control on.")
    g3, g4 = st.columns(2)
    with g3:
        figure_block(plots.sil_figure(results, colors=colors), "sil",
                     "Speech interference level; the grey band is the VIP target of our report.")
    with g4:
        figure_block(plots.cabin_spectrum_figure(results, "head", colors=colors), "head_spectrum",
                     "Sound level at the head per 1/3-octave band.")

    d1, d2, d3 = st.columns(3)
    d1.download_button("Summary table (CSV)", summary_csv_text(results), "summary.csv", "text/csv", width="stretch")
    d2.download_button("Spectra (CSV)", spectra_csv_text(results), "spectra.csv", "text/csv", width="stretch")
    if d3.button("Prepare all graphs (PNG, zip)", width="stretch"):
        buffer = io.BytesIO()
        with zipfile.ZipFile(buffer, "w") as archive:
            for figure_name, figure in plots.all_figures(results).items():
                archive.writestr(f"figures/{figure_name}.png", png_bytes(figure))
                plt.close(figure)
        d3.download_button("graphs.zip", buffer.getvalue(), "graphs.zip", "application/zip", width="stretch")

    # ---------------------------------------------------------- details
    with st.expander("More results: noise paths, windows, active control, assumptions, listen"):
        more = st.tabs(["Noise paths", "Windows", "Active control", "Source", "Assumptions", "Listen", "Files"])
        with more[0]:
            chosen_name = st.selectbox("Variant", names, format_func=lambda n: results["solutions"][n]["label"])
            show(plots.path_breakdown_figure(results, chosen_name))
            show(plots.cabin_spectrum_figure(results, "room", colors=colors))
            show(plots.coupling_penalty_figure(results, colors=colors))
            st.dataframe(pd.DataFrame(spectra_table(results)).set_index("band_hz").round(1), width="stretch")
        with more[1]:
            with_window = [n for n in names if (results["solutions"][n].get("window") or {}).get("enabled")]
            if not with_window:
                st.info("The window path is off.")
            else:
                treated = [n for n in with_window if not results["solutions"][n].get("bare_shell")] or with_window
                first = results["solutions"][treated[0]]["window"]
                st.caption(f"Glazing {first['glazing_area_m2']:.1f} m² ({', '.join(first['layers'])}). "
                           "Share of the sound power entering the cabin that comes through the windows.")
                fig, ax = plt.subplots(figsize=(9, 3.4))
                for n in with_window:
                    ax.semilogx(results["bands_hz"], [100 * x for x in results["solutions"][n]["window"]["power_share"]],
                                marker="o", ms=3, color=colors[n], label=results["solutions"][n]["label"])
                ax.set(xlabel="1/3-octave band (Hz)", ylabel="Window share (%)", ylim=(0, 100))
                ax.grid(True, which="both", alpha=0.3)
                ax.legend(fontsize=8)
                fig.tight_layout()
                show(fig)
        with more[2]:
            active = [n for n in names if "active_trim_result" in results["solutions"][n]]
            if not active:
                st.info("No variant with active control in this run.")
            for n in active:
                anc = results["solutions"][n]["active_trim_result"]
                st.markdown(f"**{results['solutions'][n]['label']}**")
                cols = st.columns(3)
                cols[0].metric("Max control voltage", f"{anc['max_voltage_rms']:.1f} V rms",
                               help=f"limit {anc['voltage_limit_rms']:.0f} V")
                cols[1].metric("Tones converged", "yes" if anc["tonal"]["converged"] else "no")
                cols[2].metric("Broadband converged", "yes" if anc["broadband"]["converged"] else "no")
                show(plots.anc_tones_figure(results, n))
                show(plots.anc_broadband_figure(results, n))
        with more[3]:
            show(plots.source_spectrum_figure(results))
            show(plots.projection_figure(results))
        with more[4]:
            def value_at(p: Params, path: str):
                section, *keys = path.split(".")
                node = getattr(p, section)
                for key in keys:
                    if not isinstance(node, dict) or key not in node:
                        return None
                    node = node[key]
                return node
            frame = pd.DataFrame([dict(parameter=r.path, value=str(value_at(run_params, r.path)), unit=r.unit,
                                       source=r.source, note=r.note, verify=r.verify or "")
                                  for r in default_params().records if not r.path.startswith(("numerics.", "visuals."))])
            only_asm = st.checkbox("Only our assumptions (ASM)", value=True)
            st.dataframe(frame[frame["source"] == "ASM"] if only_asm else frame, width="stretch", hide_index=True)
        with more[5]:
            @st.cache_data(show_spinner=False, max_entries=4)
            def listening_files(key: str, _results: dict, _visuals: dict):
                cases = synthesise(_results, _visuals)
                gain = common_gain([c.signal_pa for c in cases], _visuals["audio_headroom_db"])
                rate = int(_visuals["audio_sample_rate"])
                return [(c.label, c.sil_db, c.dba, wav_bytes(c.signal_pa, gain, rate)) for c in cases]
            if st.button("Make the sound files"):
                st.caption("All files share one gain, so the differences between them are the model's differences.")
                for label, sil, dba, data in listening_files(params_key(run_params) + str(run_accuracy), results,
                                                             run_params.visuals):
                    st.markdown(f"**{label}**: SIL {sil:.1f} dB, {dba:.1f} dB(A)")
                    st.audio(data, format="audio/wav")
        with more[6]:
            st.download_button("results.json", json_text(results), "results.json", "application/json")
            st.download_button("Config used for this run (YAML, zip)", config_zip_bytes(run_params),
                               "cabinsim_config.zip", "application/zip",
                               help="Use with: python -m cabinsim.run --config-dir config")
