"""Materials page: view, edit, add, upload and download the material database (materials.yaml).

Each category is an editable table in display units. New rows are new materials; they can be chosen
on the Solutions page straight away. Values that differ from the YAML file are written back as
ASM "[changed in app]" by the config writer when you download.
"""
from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import streamlit as st
import yaml

from cabinsim.cld import cld_from_config
from cabinsim.config_writer import yaml_texts
from cabinsim.params import Params, _strip_tags

# (category, yaml key, display column, scale to display, help)
COLUMNS = {
    "solids": [("youngs_modulus", "E (GPa)", 1e-9, "Young's modulus"), ("density", "ρ (kg/m³)", 1.0, "Density"),
               ("poisson_ratio", "ν (-)", 1.0, "Poisson ratio"), ("loss_factor", "η (-)", 1.0, "Material loss factor")],
    "panels": [("surface_mass", "m'' (kg/m²)", 1.0, "Surface mass"), ("bending_stiffness", "D (N·m)", 1.0, "Bending stiffness"),
               ("loss_factor", "η (-)", 1.0, "Loss factor"), ("thickness", "t (mm)", 1e3, "Total thickness")],
    "porous": [("flow_resistivity", "σ (kPa·s/m²)", 1e-3, "Static airflow resistivity (Miki model)"),
               ("density", "ρ (kg/m³)", 1.0, "Bulk density")],
    "viscoelastic": [("shear_modulus", "G' (MPa)", 1e-6, "Storage shear modulus at the reference frequency and the skin's cruise temperature"),
                     ("loss_factor", "β (-)", 1.0, "Material loss factor of the core"),
                     ("density", "ρ (kg/m³)", 1.0, "Density"),
                     ("reference_frequency", "f_ref (Hz)", 1.0, "Frequency at which G' is given"),
                     ("stiffening_exponent", "n (-)", 1.0, "G'(f) = G' (f/f_ref)^n")],
}
TITLES = {"solids": "Solids (skin, constraining foil)", "panels": "Panels (trim, septum)",
          "porous": "Fibrous blankets", "viscoelastic": "Viscoelastic damping cores (CLD)"}
LIMITS = {"poisson_ratio": (0.0, 0.5), "loss_factor": (0.0, 3.0)}


def _source(params: Params, category: str, name: str, key: str) -> str:
    record = next((r for r in params.records if r.path == f"materials.{category}.{name}.{key}"), None)
    return f"{record.source}: {record.note}" if record else "added in app"


def _table(params: Params, category: str) -> pd.DataFrame:
    rows = []
    for name, entry in params.materials.get(category, {}).items():
        row = {"name": name}
        for key, column, scale, _ in COLUMNS[category]:
            row[column] = entry.get(key, np.nan) * scale if entry.get(key) is not None else np.nan
        row["source"] = _source(params, category, name, COLUMNS[category][0][0])
        rows.append(row)
    return pd.DataFrame(rows)


def _problems(category: str, frame: pd.DataFrame) -> list[str]:
    issues = []
    for _, row in frame.iterrows():
        if not row["name"]:
            continue
        for key, column, _, _ in COLUMNS[category]:
            value = row[column]
            if pd.isna(value):
                issues.append(f"{row['name']}: {column} is empty")
            elif key in LIMITS and not LIMITS[key][0] <= value <= LIMITS[key][1]:
                issues.append(f"{row['name']}: {column} = {value} is outside {LIMITS[key]}")
            elif key not in LIMITS and key != "stiffening_exponent" and value <= 0:
                issues.append(f"{row['name']}: {column} must be positive")
    return issues


def _write_back(params: Params, category: str, frame: pd.DataFrame) -> None:
    old = params.materials.get(category, {})
    new = {}
    for _, row in frame.iterrows():
        name = str(row["name"]).strip() if pd.notna(row["name"]) else ""
        if not name:
            continue
        entry = dict(old.get(name, {}))
        for key, column, scale, _ in COLUMNS[category]:
            if pd.notna(row[column]):
                value = float(row[column]) / scale
                # keep the original number when only unit round-off differs
                if key in entry and np.isclose(entry[key] * scale, row[column], rtol=1e-12, atol=0):
                    continue
                entry[key] = value
        new[name] = entry
    params.materials[category] = new


def _apply_upload(params: Params) -> None:
    uploaded = st.session_state.get("materials_upload")
    if uploaded:
        params.materials = uploaded


def materials_page(params: Params) -> None:
    _apply_upload(params)
    st.markdown("Edit a value in a table, or add a row at the bottom to define a new material. New materials can be "
                "chosen on the **Solutions** page. Values that differ from `materials.yaml` are marked "
                "*ASM [changed in app]* in the downloaded file.")
    version = st.session_state.get("materials_version", 0)
    all_issues = []
    for category in COLUMNS:
        st.subheader(TITLES[category])
        frame = _table(params, category)
        config = {"source": st.column_config.TextColumn("source", disabled=True, width="large")}
        for key, column, _, help_text in COLUMNS[category]:
            config[column] = st.column_config.NumberColumn(column, help=help_text, format="%.4g")
        edited = st.data_editor(frame, num_rows="dynamic", hide_index=True, key=f"mat:{category}:{version}",
                                column_config=config, width="stretch")
        all_issues += _problems(category, edited)
        if not edited.drop(columns="source").equals(frame.drop(columns="source")):
            _write_back(params, category, edited)
    for issue in all_issues:
        st.warning(issue)

    st.subheader("Constrained-layer damping preview")
    cld_solutions = [n for n, s in params.solutions.items() if (s["skin"].get("cld") or {}).get("enabled")]
    if not cld_solutions:
        st.info("No solution uses the CLD model. Turn it on for a solution on the Solutions page.")
    else:
        name = st.selectbox("Solution", cld_solutions, format_func=lambda n: params.solutions[n]["label"], key="mat:cld")
        try:
            layers = cld_from_config(params.solutions[name]["skin"], params.materials)
            f = np.geomspace(31.5, 8000, 120)
            s = layers.solve(f)
            cols = st.columns(3)
            cols[0].metric("Added mass", f"{layers.added_mass_kg_m2:.2f} kg/m²")
            cols[1].metric("Skin loss factor, 100–2000 Hz", f"{np.mean(s['loss_factor'][(f >= 100) & (f <= 2000)]):.3f}")
            cols[2].metric("Geometric parameter Y", f"{layers.geometric_parameter:.2f}")
            fig, ax = plt.subplots(1, 2, figsize=(11, 3.6))
            ax[0].semilogx(f, s["treated_loss_factor"], label="treated area")
            ax[0].semilogx(f, s["loss_factor"], label=f"whole skin ({layers.coverage:.0%} coverage)")
            ax[0].axhline(layers.base_loss_factor, color="grey", ls=":", label="bare skin")
            ax[0].set(xlabel="Frequency (Hz)", ylabel="Loss factor η", title="RKU loss factor")
            ax[0].legend()
            ax[1].semilogx(f, s["shear_parameter"])
            ax[1].axhline(1 / np.sqrt((1 + layers.geometric_parameter) * (1 + layers.core_loss_factor**2)),
                          color="grey", ls=":", label="optimum g")
            ax[1].set(xlabel="Frequency (Hz)", ylabel="Shear parameter g", title="Shear parameter", yscale="log")
            ax[1].legend()
            for a in ax:
                a.grid(True, which="both", alpha=0.3)
            fig.tight_layout()
            st.pyplot(fig, clear_figure=True)
            plt.close(fig)
            st.caption("Damping is highest where g is near its optimum. A core that is too stiff (cold, or high "
                       "frequency) gives g ≫ optimum and little damping.")
        except (KeyError, TypeError) as error:
            st.error(f"CLD inputs incomplete: {error}")

    st.subheader("Save and load")
    cols = st.columns(2)
    cols[0].download_button("Download materials.yaml", yaml_texts(params)["materials.yaml"], "materials.yaml",
                            "text/yaml", help="Drop it into src/cabinsim/config or use with --config-dir")
    upload = cols[1].file_uploader("Load a materials.yaml", type=["yaml", "yml"], key=f"mat:upload:{version}")
    if upload is not None:
        raw = yaml.safe_load(upload.getvalue())
        materials = _strip_tags(raw, "materials", [])
        if not isinstance(materials, dict) or "solids" not in materials:
            st.error("This file has no `solids` section; is it a materials.yaml?")
        else:
            st.session_state["materials_upload"] = materials
            st.session_state["materials_version"] = version + 1
            st.rerun()
    if st.session_state.get("materials_upload") and st.button("Back to the built-in materials"):
        st.session_state.pop("materials_upload")
        st.session_state["materials_version"] = version + 1
        st.rerun()
