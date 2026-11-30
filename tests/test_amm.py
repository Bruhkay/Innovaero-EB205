"""Metamaterial (MAM) layers after Langfeldt (2018): unit cell, multi-layer wall, model."""
import numpy as np
import pytest

from cabinsim import amm

RHO, C, GAP, P = 81200.0 / (287.05 * 295.15), 344.4, 0.125, 81200.0
Z = RHO * C
M1, M2 = 6.68, 2.0
ORASTICK = dict(membrane_mass=0.092, prestress=200.0, loss_factor=1e-3)      # Langfeldt 2.4


@pytest.mark.parametrize("cell, peak_hz", [
    ((0.046, 0.046, 0.44e-3, 0.006), 260.0),    # Langfeldt 2.4, VV2: steel mass, measured and modelled
    ((0.046, 0.046, 0.45e-3, 0.014), 400.0),    # VV3: aluminium mass, measured and modelled
    ((0.137, 0.117, 11.6e-3, 0.050), 100.0),    # 4.2.2, Fig. 4.5: noise-shield cell with one mass
])
def test_cell_peaks_match_langfeldt(cell, peak_hz):
    lx, ly, mass, diameter = cell
    found = amm.cell_peak_frequency(lx, ly, ORASTICK["membrane_mass"], ORASTICK["prestress"],
                                    ORASTICK["loss_factor"], mass, diameter)
    assert found == pytest.approx(peak_hz, rel=0.05)


def closed_form_double_wall_db(f, m1, m2):
    """Two limp leaves far below the cavity limit, normal incidence: TL = 10 log10(1 + x^2),
    x = w (m1 + m2) / (2 Z) * (1 - (f / f0)^2), with f0 the mass-air-mass frequency."""
    f0 = np.sqrt(1.4 * P / GAP * (m1 + m2) / (m1 * m2)) / (2 * np.pi)
    x = 2 * np.pi * f * (m1 + m2) / (2 * Z) * (1 - (f / f0) ** 2)
    return 10 * np.log10(1 + x**2)


@pytest.mark.parametrize("f", [25.0, 50.0])
def test_transfer_matrix_matches_the_closed_form(f):
    tau = amm.wall_transmission(np.array([f]), M1, M2, GAP, RHO, C, 0.01)[0]
    assert -10 * np.log10(tau) == pytest.approx(closed_form_double_wall_db(f, M1, M2), abs=0.1)


def test_a_layer_at_the_trim_is_mass_on_the_trim():
    f = np.array([60.0, 150.0, 400.0])
    layered = amm.wall_transmission(f, M1, M2, GAP, RHO, C, 78.0, membranes=[(0.0, np.full(3, 1.5))])
    heavier = amm.wall_transmission(f, M1, M2 + 1.5, GAP, RHO, C, 78.0)
    assert layered == pytest.approx(heavier, rel=1e-9)


def test_blanket_damps_the_oblique_cavity_resonances():
    """With the blanket the double wall transmits less above f0 (Sharp's absorbent cavity)."""
    f = np.array([200.0, 300.0, 400.0])
    bare = amm.wall_transmission(f, M1, M2, GAP, RHO, C, 78.0)
    lined = amm.wall_transmission(f, M1, M2, GAP, RHO, C, 78.0, blanket_m=0.0508, flow_resistivity=12000.0)
    assert np.all(10 * np.log10(bare / lined) > 3.0)


def test_layer_outside_the_air_gap_is_rejected():
    cell = dict(cell_length_x=0.137, cell_length_y=0.117, added_mass=0.0116, mass_diameter=0.05, frame_mass=0.0,
                distance_from_trim=0.2, **ORASTICK)
    with pytest.raises(ValueError, match="air gap"):
        amm.mam_gain_db(np.array([100.0]), M1, M2, [cell], GAP, RHO, C, 78.0, blanket_m=0.0508,
                        flow_resistivity=12000.0)


def test_metamaterial_in_the_model(results):
    v1, v2 = results["solutions"]["V1_passive"], results["solutions"]["V2_amm_mpp"]
    assert v1["amm_gain_db"] is None and v1["amm_peak_hz"] is None              # no MAM layer, no gain
    assert v2["amm_peak_hz"] == pytest.approx([100.0], rel=0.05)
    gain = dict(zip(results["bands_hz"], v2["amm_gain_db"]))
    assert gain[100] > 5 and gain[125] > 5                                       # the cells' TL peak
    assert v2["added_kg_m2"] == pytest.approx(3.74, abs=0.005)                    # Table 8 kept
