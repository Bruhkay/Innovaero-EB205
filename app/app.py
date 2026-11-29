"""EB205 VIP compartment noise - team tool.

Run from the repository folder:   python -m streamlit run app/app.py
The physics is in the `cabinsim` package (the report's method with the corrections); this file only
builds the page. The model takes well under a second, so every change is recomputed at once.

Typical use on site: new material data arrive -> edit the treatment table (or add a row and tick it in a
variant) -> read the new levels -> download the config and the results.
"""
from __future__ import annotations

import io

import matplotlib.pyplot as plt
import pandas as pd
import streamlit as st

from cabinsim import plots
from cabinsim.auralisation import common_gain, synthesise, wav_bytes
from cabinsim.config_writer import config_zip_bytes
from cabinsim.export import json_text, spectra_csv_text, summary_csv_text, summary_rows
from cabinsim.model import CORRECTIONS, run
from cabinsim.params import Params, load_params

st.set_page_config(page_title="EB205 VIP compartment noise", layout="wide")
st.markdown("<style>.block-container {max-width: 1280px; padding-top: 2rem;}</style>", unsafe_allow_html=True)


@st.cache_resource
def default_params() -> Params:
    return load_params()


def tag_help(params: Params, path: str) -> str:
    record = next((r for r in params.records if r.path == path), None)
    return f"[{record.source}] {record.note}" if record else ""


def show(figure, filename: str) -> None:
    st.pyplot(figure, clear_figure=False)
    buffer = io.BytesIO()
    figure.savefig(buffer, dpi=160, format="png")
    plt.close(figure)
    st.download_button("Download PNG", buffer.getvalue(), f"{filename}.png", "image/png", key=f"png:{filename}")


params = default_params().copy()
st.title("Acoustic comfort in the VIP compartment")
st.markdown("Engine noise through the CFRP window wall to the passenger's ear, cruise at 36 000 ft "
            "(technical report method, with the corrections of `docs/CORRECTIONS.md`).")

# ================================================================== inputs
with st.expander("Inputs: corrections, source, sidewall and materials", expanded=False):
    left, middle, right = st.columns(3)
    with left:
        st.markdown("**Corrections to the report**")
        for name in CORRECTIONS:
            path = f"model.corrections.{name}"
            params.model["corrections"][name] = st.checkbox(name.replace("_", " "), params.model["corrections"][name],
                                                            help=tag_help(params, path))
        st.caption("All off = the report as submitted.")
    with middle:
        st.markdown("**Engine**")
        engine = params.engine
        engine["acoustic_efficiency"] = st.number_input("Acoustic efficiency", value=float(engine["acoustic_efficiency"]),
                                                        format="%.2e", help=tag_help(params, "engine.acoustic_efficiency"))
        engine["cruise_thrust"] = st.number_input("Cruise thrust (N)", value=float(engine["cruise_thrust"]), step=1000.0,
                                                  help=tag_help(params, "engine.cruise_thrust"))
        engine["tone_level"] = st.number_input("BPF tone above broadband (dB)", value=float(engine["tone_level"]),
                                               help=tag_help(params, "engine.tone_level"))
    with right:
        st.markdown("**Sidewall method**")
        model = params.model
        for key, label in (("flanking_cap", "Flanking limit (dB)"), ("anc_gain", "Active trim gain (dB)"),
                           ("amm_gain", "Metamaterial gain, flat (dB; correction amm_resonator off)")):
            model[key] = st.number_input(label, value=float(model[key]), help=tag_help(params, f"model.{key}"))
        amm_cfg = model["amm_model"]
        for key, label, step in (("resonant_fraction", "Metamaterial resonating share", 0.05),
                                 ("loss_factor", "Metamaterial loss factor", 0.01)):
            amm_cfg[key] = st.number_input(label, value=float(amm_cfg[key]), min_value=0.0, max_value=1.0, step=step,
                                           help=tag_help(params, f"model.amm_model.{key}"))
        params.materials["cavity_depth"] = st.number_input("Cavity depth (m)", value=float(params.materials["cavity_depth"]),
                                                           step=0.005, format="%.3f",
                                                           help=tag_help(params, "materials.cavity_depth"))

    st.markdown("**Treatment layers** (surface mass and leaf: skin = bonded to the skin, inner = trim leaf, "
                "cavity = absorbent, device = mass only, resonator = metamaterial on the trim, its gain computed when the "
                "AMM method is 'resonator'). Add a row for a new material.")
    treatments = params.materials["treatments"]
    table = pd.DataFrame([dict(key=k, label=v["label"], surface_mass=v["surface_mass"], leaf=v["leaf"])
                          for k, v in treatments.items()])
    edited = st.data_editor(table, num_rows="dynamic", hide_index=True, key="treatments",
                            column_config={"leaf": st.column_config.SelectboxColumn(
                                options=["skin", "inner", "cavity", "device", "resonator"], required=True)})
    params.materials["treatments"] = {str(row.key): dict(label=str(row.label), surface_mass=float(row.surface_mass),
                                                         leaf=str(row.leaf))
                                      for row in edited.itertuples() if isinstance(row.key, str) and row.key}
    st.markdown("**Ear positions** [x, y, z] in m (y = distance from the window wall); used by the reclined "
                "comparison only")
    ear_columns = st.columns(6)
    for offset, (key, label) in enumerate((("ear_seated", "seated"), ("ear_reclined", "lying"))):
        position = list(params.compartment[key])
        for i, axis in enumerate("xyz"):
            with ear_columns[3 * offset + i]:
                position[i] = st.number_input(f"{label} {axis}", value=float(position[i]), step=0.05, format="%.2f",
                                              min_value=0.01 if axis == "y" else None,
                                              help=tag_help(params, f"compartment.{key}"))
        params.compartment[key] = position
    st.markdown("**Layers of each variant**")
    columns = st.columns(len(params.solutions))
    for column, (name, solution) in zip(columns, params.solutions.items()):
        with column:
            solution["treatments"] = st.multiselect(solution["label"], list(params.materials["treatments"]),
                                                    default=[t for t in solution["treatments"]
                                                             if t in params.materials["treatments"]], key=f"layers:{name}")

results = run(params)
colors = plots.solution_colors(results)

# ================================================================== results
st.subheader("Results at the seated passenger's ear")
rows = pd.DataFrame(summary_rows(results))
rows["nc"] = rows["nc"].astype(str)  # NC is a number or ">70"; one type for the table
st.dataframe(rows[["label", "dba", "dba_as_submitted", "sil_db", "sil_db_as_submitted", "overall_db",
                   "loudness_sone", "nc", "nc_band_hz", "rc", "rc_tag", "added_mass_kg_m2", "added_mass_kg",
                   "fuel_kg"]].round(2), hide_index=True, width="stretch")
st.caption("dba_as_submitted / sil_db_as_submitted: the same model with every correction off (the report).")

tabs = st.tabs(["Spectra", "Reduction vs V0", "NC curves", "Ratings", "Corrections", "Reclined (A5)", "Geometry",
                "Listen", "Files"])
with tabs[0]:
    show(plots.spectra_figure(results, colors=colors), "spectra")
with tabs[1]:
    show(plots.reduction_figure(results, colors=colors), "reduction")
with tabs[2]:
    show(plots.nc_figure(results, colors=colors), "nc")
with tabs[3]:
    show(plots.ratings_figure(results, colors=colors), "ratings")
with tabs[4]:
    show(plots.corrections_figure(results, colors=colors), "corrections")
    ledger = pd.DataFrame([dict(step=s["step"], **{results["solutions"][n]["label"]: v for n, v in s["seated_dba"].items()})
                           for s in results["corrections_ledger"]])
    st.dataframe(ledger.round(1), hide_index=True)
with tabs[5]:
    reclined = results["reclined"]
    st.caption("Task A5: the passenger lying down. The level change from the seated to the lying ear is computed for "
               "the finite window wall (Rayleigh integral, energy limit at high frequency) and added to each "
               "variant's seated spectrum. The report assumed +2 dB (AS-9).")
    st.dataframe(pd.DataFrame([dict(variant=results["solutions"][n]["label"], seated_dba=results["solutions"][n]["seated"]["dba"],
                                    lying_dba=r["dba"], change_db=r["dba"] - results["solutions"][n]["seated"]["dba"],
                                    lying_sil_db=r["sil_db"], seated_nc=str(results["solutions"][n]["seated"]["nc"]),
                                    lying_nc=str(r["nc"]))
                               for n, r in reclined["solutions"].items()]).round(1), hide_index=True)
    show(plots.reclined_figure(results), "reclined")
with tabs[6]:
    show(plots.geometry_figure(results), "geometry")
    st.dataframe(pd.DataFrame(results["geometry"]["faces"]).round(3), hide_index=True)
with tabs[7]:
    st.caption("All files share one gain, so the differences are the model's. Use headphones.")
    if st.button("Make the sound files"):
        cases = synthesise(results, params.audio)
        gain = common_gain([c.signal_pa for c in cases], params.audio["headroom"])
        for case in cases:
            st.markdown(f"**{case.label}**: {case.dba:.1f} dB(A)")
            st.audio(wav_bytes(case.signal_pa, gain, int(params.audio["sample_rate"])), format="audio/wav")
with tabs[8]:
    st.download_button("results.json", json_text(results), "results.json", "application/json")
    st.download_button("spectra.csv", spectra_csv_text(results), "spectra.csv", "text/csv")
    st.download_button("summary.csv", summary_csv_text(results), "summary.csv", "text/csv")
    st.download_button("Config used (YAML, zip)", config_zip_bytes(params), "config.zip", "application/zip")
