"""Computed metamaterial gain (amm.py, correction amm_resonator)."""
import numpy as np
import pytest

from cabinsim import amm
from cabinsim.model import run

RHO, C, GAP, P = 81200.0 / (287.05 * 295.15), 344.4, 0.125, 81200.0
Z = RHO * C
M1, M2 = 6.68, 2.0


def closed_form_double_wall_db(f, m1, m2):
    """Two limp leaves far below the cavity limit, normal incidence: TL = 10 log10(1 + x^2),
    x = w (m1 + m2) / (2 Z) * (1 - (f / f0)^2), with f0 the mass-air-mass frequency."""
    f0 = np.sqrt(1.4 * P / GAP * (m1 + m2) / (m1 * m2)) / (2 * np.pi)
    x = 2 * np.pi * f * (m1 + m2) / (2 * Z) * (1 - (f / f0) ** 2)
    return 10 * np.log10(1 + x**2)


@pytest.mark.parametrize("f", [25.0, 50.0])
def test_transfer_matrix_matches_the_closed_form(f):
    tau = amm.double_wall_transmission(np.array([f]), M1, M2, GAP, RHO, C, 0.01)[0]
    assert -10 * np.log10(tau) == pytest.approx(closed_form_double_wall_db(f, M1, M2), abs=0.1)


def test_no_metamaterial_mass_gives_no_gain():
    gain = amm.amm_gain_db(np.array([50.0, 125.0, 1000.0]), M1, M2, [(0.0, 0.6, 105.0, 0.15)], GAP, RHO, C, 78.0, 439.0)
    assert gain == pytest.approx([0.0, 0.0, 0.0], abs=1e-9)


def test_static_mass_far_below_resonance_is_the_mass_law_change():
    gain = amm.amm_gain_db(np.array([25.0]), M1, M2, [(1.0, 0.0, 105.0, 0.15)], GAP, RHO, C, 0.01, 439.0)[0]
    expected = closed_form_double_wall_db(25.0, M1, M2 + 1.0) - closed_form_double_wall_db(25.0, M1, M2)
    assert gain == pytest.approx(expected, abs=0.1)


def test_resonator_acts_at_its_tuning_frequency():
    bands = np.array([63.0, 80.0, 100.0, 125.0, 160.0, 200.0, 250.0])
    gain = amm.amm_gain_db(bands, M1, M2, [(1.0, 0.6, 125.0, 0.15)], GAP, RHO, C, 0.01, 439.0)
    assert bands[np.argmax(gain)] == 125.0


def test_resonator_method_in_the_model(params):
    computed = run(params, {"amm_resonator": True})["solutions"]
    flat = run(params, {"amm_resonator": False})["solutions"]
    v2 = computed["V2_amm_mpp"]
    assert v2["amm_tuning_hz"] == pytest.approx([params.materials["treatments"]["amm_mpp"]["tuning_frequency"]])
    assert computed["V1_passive"]["amm_gain_db"] is None                  # no resonator layer, no gain
    assert computed["V1_passive"]["seated"]["dba"] == pytest.approx(flat["V1_passive"]["seated"]["dba"])
    assert flat["V2_amm_mpp"]["seated"]["dba"] < v2["seated"]["dba"] < computed["V1_passive"]["seated"]["dba"]


def test_auto_tuning_is_f0_with_the_metamaterial_mass(params):
    edited = params.copy()
    edited.materials["treatments"]["amm_mpp"]["tuning_frequency"] = "auto"
    assert run(edited)["solutions"]["V2_amm_mpp"]["amm_tuning_hz"] == pytest.approx([105.5], abs=0.5)


def test_blanket_damps_the_oblique_cavity_resonances():
    """With the blanket the double wall transmits less above f0 (Sharp's absorbent cavity)."""
    f = np.array([200.0, 300.0, 400.0])
    bare = amm.double_wall_transmission(f, M1, M2, GAP, RHO, C, 78.0)
    lined = amm.double_wall_transmission(f, M1, M2, GAP, RHO, C, 78.0, blanket_m=0.0508, flow_resistivity=12000.0)
    assert np.all(10 * np.log10(bare / lined) > 3.0)
