"""Checks added with the 2026-11-26 audit: report frequencies, variant build-ups, the bridge
calibration, the AMM layer, the MPP model, NC / RC and the report scenario."""
import dataclasses

import numpy as np
import pytest

from cabinsim import metrics
from cabinsim.cabin import maa_mpp_absorption
from cabinsim.pipeline import build_shared, closed_form_frequencies
from cabinsim.scenario import apply_scenario
from cabinsim.sidewall.bridge import point_bridge_tl_db
from cabinsim.sidewall.closed_form import coincidence_frequency
from cabinsim.sidewall.stack import build_sidewall
from cabinsim.sidewall.tmm import ResonatorLayer
from cabinsim.sidewall.transmission import (FinitePanel, diffuse_average, incidence_tables, sea_level_air)


def test_report_characteristic_frequencies(params):
    shared = build_shared(params, fast=True)
    cf = closed_form_frequencies(shared)
    assert cf["ring_frequency_hz"] == pytest.approx(358.0, abs=1.0)          # report 358 Hz
    assert cf["mass_air_mass_hz"] == pytest.approx(123.0, abs=1.5)           # report 123 Hz (V1, m2 = 2.0)
    assert cf["double_wall_limit_hz"] == pytest.approx(439.0, abs=1.0)       # report 439 Hz
    assert cf["bay_f11_flat_hz"] == pytest.approx(335.0, abs=1.0)            # report 335 Hz


def test_variant_masses_follow_report_table_8(params, flight):
    masses = {name: build_sidewall(name, s, params.materials, params.fuselage, flight).surface_mass_kg_m2
              for name, s in params.solutions.items()}
    base = masses["V0_bare"]
    assert masses["V1_passive"] - base == pytest.approx(2.74, abs=0.01)
    assert masses["V2_amm_mpp"] - base == pytest.approx(3.74, abs=0.01)
    assert masses["V3_active_trim"] - base == pytest.approx(4.04, abs=0.01)
    assert masses["V3_1_anc"] - base == pytest.approx(3.74, abs=0.01)


def test_bare_shell_is_skin_only(params, flight):
    wall = build_sidewall("V0", params.solutions["V0_bare"], params.materials, params.fuselage, flight)
    assert wall.bare and len(wall.layers) == 1 and wall.mass_air_mass_hz is None


def test_amm_resonator_is_tuned_to_its_own_mass_air_mass_frequency(params, flight):
    wall = build_sidewall("V2", params.solutions["V2_amm_mpp"], params.materials, params.fuselage, flight)
    amm = [layer for layer in wall.layers if isinstance(layer, ResonatorLayer)][0]
    assert amm.resonance_hz == pytest.approx(wall.mass_air_mass_hz)
    assert amm.surface_mass_kg_m2 == pytest.approx(1.0)
    # far below resonance it moves as its full mass, far above only the static part
    assert abs(amm.impedance(2 * np.pi * 5.0)) / (2 * np.pi * 5.0) == pytest.approx(1.0, rel=0.02)
    assert abs(amm.impedance(2 * np.pi * 5000.0)) / (2 * np.pi * 5000.0) == pytest.approx(0.4, rel=0.02)


def test_bridge_reproduces_sharp_in_sea_level_air(params, flight):
    """With sea-level air on both sides, the calibrated bridge path must give Sharp's TL_B back."""
    sea = sea_level_air()
    sea_flight = dataclasses.replace(flight, outside=sea, cabin=sea)
    wall = build_sidewall("V1", params.solutions["V1_passive"], params.materials, params.fuselage, sea_flight)
    bands = np.array([250.0, 500.0, 1000.0])
    tables = incidence_tables(bands, wall, sea_flight, FinitePanel(1.066, 0.8), params.bridge, 181, 7, 1, 181)
    expected = point_bridge_tl_db(bands, wall.skin.surface_mass_kg_m2, wall.trim.surface_mass_kg_m2,
                                  coincidence_frequency(sea.sound_speed_m_s, wall.skin.surface_mass_kg_m2,
                                                        wall.skin.bending_stiffness_nm),
                                  params.bridge["point_spacing"], params.bridge["isolator_gain"])
    assert tables.diffuse_tl_db("bridge") == pytest.approx(expected, abs=0.05)


def test_bridge_is_weaker_at_cruise_than_at_sea_level(params, flight):
    """Low outside impedance at altitude: the skin moves less per incident intensity, so the bridge
    path (driven by skin motion) transmits less than Sharp's sea-level value."""
    wall = build_sidewall("V1", params.solutions["V1_passive"], params.materials, params.fuselage, flight)
    bands = np.array([500.0, 1000.0])
    tables = incidence_tables(bands, wall, flight, FinitePanel(1.066, 0.8), params.bridge, 61, 5, 1, 61)
    sea = sea_level_air()
    sharp = point_bridge_tl_db(bands, wall.skin.surface_mass_kg_m2, wall.trim.surface_mass_kg_m2,
                               coincidence_frequency(sea.sound_speed_m_s, wall.skin.surface_mass_kg_m2,
                                                     wall.skin.bending_stiffness_nm),
                               params.bridge["point_spacing"], params.bridge["isolator_gain"])
    assert np.all(tables.diffuse_tl_db("bridge") - sharp > 3.0)


def test_maa_mpp_absorption_is_physical(flight):
    f = np.geomspace(50, 5000, 60)
    alpha = maa_mpp_absorption(f, 0.0005, 0.0005, 0.01, 0.010, flight.cabin)
    assert np.all((alpha >= 0) & (alpha <= 1))
    assert alpha.max() > 0.5                         # a tuned MPP absorbs well near its resonance


def test_nc_and_rc_on_a_curve():
    bands = np.array([50, 63, 80, 100, 125, 160, 200, 250, 315, 400, 500, 630, 800, 1000, 1250, 1600, 2000, 2500,
                      3150, 4000, 5000.0])
    octave_nc50 = dict(zip(metrics.NC_OCTAVES_HZ, metrics.NC_CURVES[50]))
    # three equal 1/3-octave bands per octave sum to the NC-50 octave level
    levels = np.array([octave_nc50[min(metrics.NC_OCTAVES_HZ, key=lambda o: abs(np.log2(b / o)))] - 10 * np.log10(3)
                       for b in bands])
    nc = metrics.noise_criterion(bands, levels)
    assert nc["nc"] == 50 and nc["nc_continuous"] == pytest.approx(50.0, abs=0.2)
    rc = metrics.room_criterion_mark2(bands, levels)
    assert rc["rc"] == round(np.mean([octave_nc50[500], octave_nc50[1000], octave_nc50[2000]]))


def test_report_scenario_switches(params):
    report = apply_scenario(params, "report")
    assert not report.tbl["enabled"] and not report.engine["mirror_left_engine"]
    assert not report.cabin["reverberant_field"] and report.cabin["head_distance_from_trim"] == 1.0
    assert params.tbl["enabled"]                     # the original is not changed
