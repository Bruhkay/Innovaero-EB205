"""Window path, flanking-cap option and SIL3."""
import numpy as np
import pytest

from cabinsim.geometry import cylinder_panels
from cabinsim.metrics import speech_interference_level, speech_interference_level_3
from cabinsim.sidewall.window import build_window, window_area_fraction

BANDS = np.array([400, 500, 630, 800, 1000, 1250, 1600, 2000, 2500, 3150, 4000, 5000.0])


def test_glazing_area_matches_window_count(params):
    f = params.fuselage
    panels = cylinder_panels(f["radius"], tuple(f["cabin_section_x"]), f["floor_height"],
                             params.numerics["panel_length"], params.numerics["panel_angle"])
    phi = window_area_fraction(panels, f["window"], f["floor_height"], np.deg2rad(params.numerics["panel_angle"]))
    w = f["window"]
    expected = 2 * (f["cabin_section_x"][1] - f["cabin_section_x"][0]) / w["pitch"] * w["width"] * w["height"] * w["clear_area_factor"]
    assert (phi * panels.areas_m2).sum() == pytest.approx(expected, rel=1e-6)
    assert np.all((phi >= 0) & (phi < 1))


def test_window_stack(params):
    window = build_window(params.fuselage["window"], params.materials)
    assert [layer.name for layer in window.layers] == ["outer pane", "pane gap", "middle pane", "reveal", "inner pane"]
    assert window.surface_mass_kg_m2 == pytest.approx(1190 * (0.0095 + 0.005 + 0.004), rel=1e-6)
    assert len(build_window(params.fuselage["window"], params.materials, with_inner_pane=False).layers) == 3


def test_sil3_of_flat_spectrum():
    flat = np.full(len(BANDS), 60 - 10 * np.log10(3))
    assert speech_interference_level_3(BANDS, flat) == pytest.approx(60.0, abs=0.05)
    sloped = flat.copy()
    sloped[BANDS < 700] += 10                                        # loud 500 Hz octave: SIL > SIL3
    assert speech_interference_level(BANDS, sloped) > speech_interference_level_3(BANDS, sloped)


def test_flanking_cap_floors_tau():
    from cabinsim.pipeline import apply_flanking_cap
    from cabinsim.sidewall.transmission import TransmissionTables

    class Wall:
        bare = False
    tables = TransmissionTables(np.array([1000.0]), np.zeros(2), np.zeros(1), np.full((1, 2, 1), 1e-7),
                                np.ones((1, 2, 1)), np.array([1e-3]))
    capped = apply_flanking_cap(tables, {"flanking_cap": True, "cap_db": 48.0}, Wall())
    assert np.allclose(capped.tau_air, 10 ** -4.8) and np.all(capped.bridge_transfer == 0)
    assert apply_flanking_cap(tables, {"flanking_cap": False, "cap_db": 48.0}, Wall()) is tables
