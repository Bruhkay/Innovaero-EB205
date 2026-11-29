"""Validation page: formula checks against closed forms / references, and the unit test suite."""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import streamlit as st

from cabinsim.atmosphere import flight_condition
from cabinsim.cabin import maa_mpp_absorption
from cabinsim.formula_checks import _crandall_alpha, bridge_air_ratios, run_checks
from cabinsim.params import Params

REPO = Path(__file__).resolve().parents[1]


@st.cache_data(show_spinner=False, max_entries=8)
def _checks(key: str, _params: Params) -> list[dict]:
    return run_checks(_params)


def validation_page(params: Params, key: str):
    st.markdown("Each model is compared with an independent closed form, a second numerical route, or a published "
                "value. The table follows your current inputs (materials and solutions).")
    rows = _checks(key, params)
    passed = sum(r["passed"] for r in rows)
    st.metric("Formula checks passed", f"{passed} / {len(rows)}")
    frame = pd.DataFrame(rows)
    frame.insert(0, "status", np.where(frame["passed"], "✅", "❌"))
    frame["tolerance"] = [(f"{t:.2%}" if t >= 1e-3 else f"{t:.0e} rel.") if k == "rel" else f"± {t:g}" for t, k in zip(frame["tolerance"], frame["tol_kind"])]
    groups = st.multiselect("Groups", list(dict.fromkeys(frame["group"])), default=list(dict.fromkeys(frame["group"])))
    view = frame[frame["group"].isin(groups)][["status", "group", "check", "model", "reference", "unit", "tolerance",
                                                 "reference_source", "how"]]
    st.dataframe(view, hide_index=True, width="stretch",
                 column_config={"model": st.column_config.NumberColumn(format="%.5g"),
                                "reference": st.column_config.NumberColumn(format="%.5g")})

    st.subheader("Comparison with a measurement (indicative)")
    slot = st.container()

    with st.expander("Micro-perforated panel: Maa approximation vs exact tube solution"):
        mpp = next((s["mpp"] for s in params.solutions.values() if (s.get("mpp") or {}).get("enabled")), None)
        if mpp is None:
            st.info("No solution with an MPP.")
        else:
            air = flight_condition(params.flight).cabin
            f = np.geomspace(100, 6000, 400)
            args = (mpp["hole_diameter"], mpp["plate_thickness"], mpp["porosity"], mpp["cavity_depth"], air)
            fig, ax = plt.subplots(figsize=(7, 3.4))
            ax.semilogx(f, maa_mpp_absorption(f, *args), label="Maa (used in the model)")
            ax.semilogx(f, _crandall_alpha(f, *args), "--", label="Crandall (exact tube)")
            ax.set(xlabel="Frequency (Hz)", ylabel="Absorption α", ylim=(0, 1))
            ax.grid(True, which="both", alpha=0.3)
            ax.legend()
            fig.tight_layout()
            st.pyplot(fig, clear_figure=True)
            plt.close(fig)

    st.subheader("Unit tests")
    st.caption("Runs the whole pytest suite of the repository (about 2 minutes).")
    if st.button("Run unit tests"):
        with st.spinner("Running pytest..."):
            result = subprocess.run([sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider"], cwd=REPO,
                                    capture_output=True, text=True, timeout=900)
        summary = (result.stdout.strip().splitlines() or ["no output"])[-1]
        (st.success if result.returncode == 0 else st.error)(summary)
        with st.expander("Output"):
            st.code(result.stdout[-6000:] + result.stderr[-2000:])
    return slot


def measurement_comparison(results: dict | None) -> None:
    """Model bridge/air power ratio next to the HAW Hamburg A320 measurement (filled in after the run)."""
    treated = [n for n, v in (results or {}).get("solutions", {}).items() if not v.get("bare_shell")]
    if not treated:
        st.info("Run the model to compare its bridge path with the HAW Hamburg A320 measurement.")
    else:
        chosen = st.selectbox("Solution", treated, format_func=lambda n: results["solutions"][n]["label"], key="val:ratio")
        ratios = pd.DataFrame(bridge_air_ratios(results, chosen))
        ratios.columns = ["above (Hz)", "model: bridge / air", "HAW A320: structure-borne / air"]
        st.dataframe(ratios, hide_index=True, width="stretch",
                     column_config={c: st.column_config.NumberColumn(format="%.2f") for c in ratios.columns[1:]})
        st.caption("Measured on an A320ceo sidewall panel with its original lining (Plaumann et al., SAVE conference, "
                   "HAW Hamburg). Aircraft, wall and excitation differ from the 787 model, so this is a check of the "
                   "trend, not a pass/fail test.")

