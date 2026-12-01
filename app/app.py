"""EB205 VIP compartment noise - team tool.

Run from the repository folder:   python -m streamlit run app/app.py
The physics is in the `cabinsim` package (the report's method with the corrections); this file only builds
the page. The model takes well under a second, so every change is recomputed at once.

Layout: the sidebar has three steps (1 the layers of a variant, 2 edit or add a material, 3 expert
settings, closed by default); the page shows the results, with the change against the defaults.
Edits live in the browser session; download the config (Files tab) to keep them.
"""
from __future__ import annotations

import copy
import io
import re

import matplotlib.pyplot as plt
import pandas as pd
import streamlit as st

from cabinsim import amm, plots
from cabinsim.auralisation import common_gain, synthesise, wav_bytes
from cabinsim.config_writer import config_zip_bytes
from cabinsim.export import json_text, spectra_csv_text, summary_csv_text, summary_rows
from cabinsim.model import CORRECTIONS, LAYER_FIELDS, layer_mass, run
from cabinsim.params import Params, load_params

st.set_page_config(page_title="EB205 VIP compartment noise", layout="wide", initial_sidebar_state="collapsed")
st.markdown("<style>.block-container {max-width: 1280px; padding-top: 2rem;}</style>", unsafe_allow_html=True)

TYPE_NAMES = {"skin_layer": "Layer bonded to the skin", "absorber": "Absorber (blanket) in the cavity",
              "trim": "Trim panel or septum", "metamaterial": "Metamaterial (MAM) layer in the cavity",
              "active": "Active control"}
# field: (label, factor from SI to the shown unit, step, what it does)
FIELDS = {
    "surface_mass": ("Surface mass (kg/m²)", 1.0, 0.05, "Mass per square metre of wall."),
    "density": ("Density (kg/m³)", 1.0, 0.5, "With the thickness it gives the mass."),
    "thickness": ("Thickness (mm)", 1e3, 1.0, "With the density it gives the mass."),
    "flow_resistivity": ("Flow resistivity (Pa·s/m²)", 1.0, 1000.0,
                         "How strongly the blanket damps the cavity (used in the metamaterial calculation)."),
    "cell_length_x": ("Cell length (mm)", 1e3, 1.0, "Edge of one membrane cell; must stay well below the wavelength."),
    "cell_length_y": ("Cell width (mm)", 1e3, 1.0, "Other edge of the cell."),
    "membrane_mass": ("Membrane mass (g/m²)", 1e3, 1.0, "Surface mass of the membrane film."),
    "prestress": ("Membrane prestress (N/m)", 1.0, 10.0, "Tension of the film; higher = higher peak frequency."),
    "loss_factor": ("Loss factor (0-1)", 1.0, 0.001, "Damping of the membrane material; higher = lower, wider peak."),
    "added_mass": ("Added mass per cell (g)", 1e3, 0.1, "The weight at the centre of each cell; heavier = lower peak."),
    "mass_diameter": ("Added mass diameter (mm)", 1e3, 1.0, "Diameter of that weight; larger = higher, wider peak."),
    "frame_mass": ("Cell frame (kg/m²)", 1.0, 0.01, "Mass of the frame holding the cells (counts in the mass only)."),
    "distance_from_trim": ("Distance from the trim (mm)", 1e3, 1.0, "Where the MAM layer sits in the air gap."),
    "reduction": ("Reduction at the ear (dB)", 1.0, 0.5, "Taken off the level at the ear inside the band."),
}


@st.cache_resource
def default_params() -> Params:
    return load_params()


@st.cache_resource
def default_results() -> dict:
    return run(default_params())


def tag_help(params: Params, path: str) -> str:
    record = next((r for r in params.records if r.path == path), None)
    return f"[{record.source}] {record.note}" if record else ""


def show(figure, filename: str) -> None:
    st.pyplot(figure, clear_figure=False)
    buffer = io.BytesIO()
    figure.savefig(buffer, dpi=160, format="png")
    plt.close(figure)
    st.download_button("Download PNG", buffer.getvalue(), f"{filename}.png", "image/png", key=f"png:{filename}")


def session() -> st.session_state:
    """Materials (the defaults + the ones added) and the user's own variants, kept across reruns."""
    ss = st.session_state
    if "materials" not in ss:
        ss.materials = copy.deepcopy(default_params().materials["treatments"])
    if "custom" not in ss:
        ss.custom = {}                       # key -> dict(label, description, treatments, base)
    return ss


def reset() -> None:
    for key in list(st.session_state):
        del st.session_state[key]


def material_inputs(prefix: str, kind: str, item: dict) -> dict:
    """Inputs for the properties of one material (only the ones the model uses); returns the edited item."""
    out = dict(item)
    for field in LAYER_FIELDS[kind]:
        if field == "band":
            low, high = st.columns(2)
            out["band"] = [low.number_input("Band from (Hz)", value=float(item["band"][0]), min_value=1.0, step=10.0,
                                            key=f"{prefix}:band0"),
                           high.number_input("Band to (Hz)", value=float(item["band"][1]), min_value=1.0, step=10.0,
                                             key=f"{prefix}:band1")]
            st.caption("The band in which the reduction applies.")
            continue
        label, factor, step, what = FIELDS[field]
        out[field] = st.number_input(label, value=float(item[field]) * factor, min_value=0.0, step=step,
                                     format="%.3f" if step < 0.01 else None, key=f"{prefix}:{field}") / factor
        st.caption(what)
    if kind == "metamaterial":
        cell = [float(out[k]) for k in ("cell_length_x", "cell_length_y", "membrane_mass", "prestress", "loss_factor",
                                        "added_mass", "mass_diameter")]
        st.info(f"This cell's TL peak: {amm.cell_peak_frequency(*cell):.0f} Hz · layer mass "
                f"{layer_mass(dict(out, type=kind)):.2f} kg/m²  (Langfeldt 2018 model)")
    return out


def flatten(node, path: str = "") -> dict:
    if isinstance(node, dict):
        out = {}
        for key, value in node.items():
            out.update(flatten(value, f"{path}.{key}" if path else str(key)))
        return out
    return {path: node}


def with_unit(field: str, value) -> str:
    """A material property as the page shows it, with its unit."""
    if field == "band":
        return f"{value[0]:g}-{value[1]:g} Hz"
    if field not in FIELDS or not isinstance(value, (int, float)):
        return str(value)
    label, factor, _, _ = FIELDS[field]
    unit = label[label.find("(") + 1:-1] if "(" in label else ""
    return f"{value * factor:g} {unit}".strip()


def changes(params: Params, base: Params, custom: dict) -> list[str]:
    """One plain line per new variant and per expert setting that differs from the defaults."""
    lines = []
    materials = params.materials["treatments"]
    for name, variant in custom.items():
        start = params.solutions[variant["base"]]
        added = [materials[k]["label"] for k in variant["treatments"] if k not in start["treatments"]]
        removed = [materials[k]["label"] for k in start["treatments"] if k not in variant["treatments"]]
        lines.append(f"**{variant['label']}**: a copy of {start['label']}; " +
                     "; ".join([f"added {a}" for a in added] + [f"removed {r}" for r in removed]))
    for key, item in materials.items():
        if key not in base.materials["treatments"]:
            values = ", ".join(f"{f.replace('_', ' ')} {with_unit(f, item[f])}" for f in LAYER_FIELDS[item["type"]])
            lines.append(f"New material **{item['label']}** ({TYPE_NAMES[item['type']].lower()}): {values}")
    for section in ("engine", "compartment", "materials", "model"):
        now, old = flatten(getattr(params, section)), flatten(getattr(base, section))
        for path in sorted(set(now) | set(old)):
            if path.startswith("treatments."):
                continue
            a, b = old.get(path), now.get(path)
            if a != b and not (isinstance(a, float) and isinstance(b, float) and abs(a - b) < 1e-9):
                lines.append(f"Expert setting {section} › {path.replace('.', ' › ')}: {a} → {b} (all variants)")
    return lines


# ================================================================== sidebar: three steps
ss = session()
params = default_params().copy()
defaults = list(params.solutions)                                      # V0-V3: never changed here
for name, variant in ss.custom.items():
    params.solutions[name] = dict(label=variant["label"], description=variant["description"],
                                  treatments=list(variant["treatments"]), _copied_from=variant["base"])
params.materials["treatments"] = copy.deepcopy(ss.materials)
names = list(params.solutions)
variant_of = {params.solutions[n]["label"]: n for n in names}          # shown label -> key
type_of = {name: kind for kind, name in TYPE_NAMES.items()}


def short(name: str) -> str:
    return params.solutions[name]["label"].split(":")[0].split()[0]


with st.sidebar:
    st.header("1 · Add a material")
    st.caption("Every material you add makes a new variant (V4, V5, ...). V0-V3 never change.")
    kind = type_of[st.selectbox("Type", list(type_of), key="new_type")]
    template = next(v for v in default_params().materials["treatments"].values() if v["type"] == kind)
    round_ = ss.setdefault("added", 0)                 # new widget keys after each add -> an empty form
    with st.form(f"add:{kind}:{round_}", border=False):  # all fields are taken together when the button is pressed
        label = st.text_input("Name", value="", placeholder="e.g. Melamine foam, supplier X", key=f"new_name:{round_}")
        st.caption("Start values are those of the current material of this type; change them to the new data.")
        item = material_inputs(f"new:{kind}:{round_}", kind, template)
        start = variant_of[st.selectbox("Start from (a copy; it is not changed)", list(variant_of),
                                        index=min(3, len(names) - 1), key=f"new_base:{round_}")]
        replace = st.checkbox(f"Replace its {TYPE_NAMES[kind].lower()} (if it has one)", value=kind != "metamaterial"
                              and kind != "active", key=f"new_replace:{round_}")
        submitted = st.form_submit_button("Add material", type="primary")
    if submitted:
        if not label.strip():
            st.error("Give the material a name first.")
        elif label.strip().lower() in {m["label"].lower() for m in ss.materials.values()}:
            st.error(f"There is already a material called {label.strip()}.")
        else:
            key = re.sub(r"[^a-z0-9]+", "_", label.strip().lower()).strip("_") or "material"
            while key in ss.materials:
                key += "_new"
            ss.materials[key] = dict(item, label=label.strip(), type=kind)
            layers = [k for k in params.solutions[start]["treatments"]
                      if not (replace and ss.materials[k]["type"] == kind)] + [key]
            number = len(defaults) + len(ss.custom)
            while f"V{number}_custom" in ss.custom:
                number += 1
            ss.custom[f"V{number}_custom"] = dict(label=f"V{number}: {short(start)} + {label.strip()}",
                                                  description=f"{params.solutions[start]['label']} + {label.strip()}",
                                                  treatments=layers, base=start)
            ss.flash = f"Made V{number}: {short(start)} + {label.strip()}."
            ss.added = round_ + 1
            st.rerun()
    if "flash" in ss:
        st.success(ss.pop("flash"))

    st.header("2 · Your variants")
    if not ss.custom:
        st.caption("None yet: add a material above.")
    else:
        own = {v["label"]: k for k, v in ss.custom.items()}
        name = own[st.selectbox("Variant", list(own), key="own")]
        variant = ss.custom[name]
        st.caption(f"Starts from {params.solutions[variant['base']]['label']}. Tick its layers:")
        for key, material in ss.materials.items():
            used = key in variant["treatments"]
            ticked = st.checkbox(material["label"], value=used, key=f"use:{name}:{key}",
                                 help=f"{TYPE_NAMES[material['type']]}, {layer_mass(material):.2f} kg/m²")
            if ticked and not used:
                variant["treatments"].append(key)
            elif used and not ticked:
                variant["treatments"].remove(key)
        for key in [k for k in variant["treatments"] if k not in default_params().materials["treatments"]]:
            with st.expander(f"Edit {ss.materials[key]['label']}"):
                ss.materials[key] = material_inputs(f"edit:{key}", ss.materials[key]["type"], ss.materials[key])
        if st.button("Delete this variant"):
            del ss.custom[name]
            st.rerun()

    st.header("3 · Expert settings")
    with st.expander("Corrections, engine, wall, skin, ear positions (change every variant, V0-V3 too)"):
        st.markdown("**Corrections to the report** (all off = the report as submitted)")
        for name in CORRECTIONS:
            params.model["corrections"][name] = st.checkbox(name.replace("_", " "), params.model["corrections"][name],
                                                            help=tag_help(params, f"model.corrections.{name}"),
                                                            key=f"corr:{name}")
        st.markdown("**Engine**")
        engine = params.engine
        engine["acoustic_efficiency"] = st.number_input("Acoustic efficiency", value=float(engine["acoustic_efficiency"]),
                                                        format="%.2e", help=tag_help(params, "engine.acoustic_efficiency"))
        engine["cruise_thrust"] = st.number_input("Cruise thrust (N)", value=float(engine["cruise_thrust"]), step=1000.0,
                                                  help=tag_help(params, "engine.cruise_thrust"))
        engine["tone_level"] = st.number_input("Fan tone above the broadband noise (dB)", value=float(engine["tone_level"]),
                                               help=tag_help(params, "engine.tone_level"))
        st.markdown("**Wall**")
        model = params.model
        model["flanking_cap"] = st.number_input("Flanking limit (dB)", value=float(model["flanking_cap"]),
                                                help=tag_help(params, "model.flanking_cap"))
        params.materials["cavity_depth"] = st.number_input("Cavity depth (m)", value=float(params.materials["cavity_depth"]),
                                                           step=0.005, format="%.3f",
                                                           help=tag_help(params, "materials.cavity_depth"))
        st.markdown("**Skin (outer shell)**")
        skin = params.materials["skin"]
        skin["thickness"] = st.number_input("Thickness (mm)", value=float(skin["thickness"]) * 1e3, step=0.1,
                                            min_value=0.1, help=tag_help(params, "materials.skin.thickness")) / 1e3
        skin["density"] = st.number_input("Density (kg/m³)", value=float(skin["density"]), step=10.0, min_value=1.0,
                                          help=tag_help(params, "materials.skin.density"))
        skin["youngs_modulus"] = st.number_input("E, quasi-isotropic (GPa)", value=float(skin["youngs_modulus"]) / 1e9,
                                                 step=1.0, min_value=0.1,
                                                 help=tag_help(params, "materials.skin.youngs_modulus")) * 1e9
        low, high = skin["youngs_modulus_range"]
        skin["youngs_modulus_range"] = [
            st.number_input("E, lower principal (GPa)", value=float(low) / 1e9, step=1.0, min_value=0.1,
                            help=tag_help(params, "materials.skin.youngs_modulus_range")) * 1e9,
            st.number_input("E, upper principal (GPa)", value=float(high) / 1e9, step=1.0, min_value=0.1,
                            help=tag_help(params, "materials.skin.youngs_modulus_range")) * 1e9]
        skin["poisson_ratio"] = st.number_input("Poisson ratio", value=float(skin["poisson_ratio"]), step=0.01,
                                                min_value=0.0, max_value=0.49,
                                                help=tag_help(params, "materials.skin.poisson_ratio"))
        st.caption(f"Skin {skin['density'] * skin['thickness']:.2f} kg/m². Aluminium: the same E in all three fields.")
        st.markdown("**Ear positions** [x, y, z] m, y = distance from the window wall (lying comparison only)")
        for key, label in (("ear_seated", "Seated"), ("ear_reclined", "Lying")):
            position = list(params.compartment[key])
            cols = st.columns(3)
            for i, axis in enumerate("xyz"):
                position[i] = cols[i].number_input(f"{label} {axis}", value=float(position[i]), step=0.05,
                                                   format="%.2f", min_value=0.01 if axis == "y" else None,
                                                   help=tag_help(params, f"compartment.{key}"))
            params.compartment[key] = position
    st.button("Reset everything to the defaults", on_click=reset)

for name in names:                                                     # the user's variants after the sidebar edits
    if name in ss.custom:
        params.solutions[name]["treatments"] = [k for k in ss.custom[name]["treatments"] if k in ss.materials]
params.materials["treatments"] = copy.deepcopy(ss.materials)

# ================================================================== headline
st.title("Acoustic comfort in the VIP compartment")
st.markdown("Engine noise through the CFRP window wall to the passenger's ear at 36 000 ft. Add a material on the "
            "left to make a new variant; V0-V3 stay as they are.")
results = run(params)
base = default_results()
for row in range(0, len(names), 4):
    cards = st.columns(4)
    for card, name in zip(cards, names[row:row + 4]):
        now = results["solutions"][name]
        if name in ss.custom:
            reference = ss.custom[name]["base"]
            delta = now["seated"]["dba"] - results["solutions"][reference]["seated"]["dba"]
            note = f"{delta:+.1f} dB vs {short(reference)}"
        else:
            delta = now["seated"]["dba"] - base["solutions"][name]["seated"]["dba"]
            note = f"{delta:+.1f} dB vs default" if abs(delta) >= 0.05 else None
        nc = now["seated"]["nc"]
        card.metric(now["label"], f"{now['seated']['dba']:.1f} dB(A)", delta=note, delta_color="inverse")
        card.caption(f"{'NC-' + str(nc) if not isinstance(nc, str) else nc} · {now['added_kg']:.0f} kg added")
edits = changes(params, default_params(), ss.custom)
with st.expander(f"What you changed ({len(edits)})" if edits else "Defaults: the report's method with the corrections"):
    st.markdown("\n".join(f"- {line}" for line in edits) if edits else "Nothing changed yet.")
colors = plots.solution_colors(results)

# ================================================================== details
st.subheader("All results at the seated passenger's ear")
rows = pd.DataFrame(summary_rows(results))
rows["nc"] = rows["nc"].astype(str)  # NC is a number or ">70"; one type for the table
columns = {"label": "Variant", "dba": "dB(A)", "dba_as_submitted": "dB(A), report", "sil_db": "SIL (dB)",
           "sil_db_as_submitted": "SIL, report", "overall_db": "Overall (dB)", "loudness_sone": "Loudness (sone)",
           "nc": "NC", "nc_band_hz": "NC set at (Hz)", "rc": "RC", "rc_tag": "RC tag", "added_mass_kg_m2": "Added (kg/m²)",
           "added_mass_kg": "Added (kg)", "fuel_kg": "Fuel, 14 h (kg)"}
table = rows[list(columns)].round(1)
table["added_mass_kg_m2"] = rows["added_mass_kg_m2"].round(2)
st.dataframe(table.rename(columns=columns), hide_index=True, width="stretch")
st.caption("'report' columns: the same model with the corrections C1-C3 off. The metamaterial is computed in both "
           "(Langfeldt 2018), so V2 and V3 differ from the printed report (52.7 and 51.5 dB(A)). "
           "RC tag: R = rumble, N = neutral, H = hiss.")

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
