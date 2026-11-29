"""Report Table 1 (air), Table 4 (geometry) and section 3.2-3.3 / Table 5 first row (source)."""
import numpy as np
import pytest

from cabinsim.geometry import compartment_faces, incidence


def test_air_matches_report_table_1(flight):
    out, cab = flight.outside, flight.cabin
    assert out.temperature_k == pytest.approx(216.8, abs=0.1)
    assert out.pressure_pa == pytest.approx(22729, abs=10)
    assert out.density_kg_m3 == pytest.approx(0.365, abs=0.001)
    assert out.sound_speed_m_s == pytest.approx(295.2, abs=0.1)
    assert out.impedance_rayl == pytest.approx(107.8, abs=0.1)
    assert cab.pressure_pa == pytest.approx(81199, abs=5)
    assert cab.density_kg_m3 == pytest.approx(0.958, abs=0.001)
    assert cab.sound_speed_m_s == pytest.approx(344.4, abs=0.1)
    assert cab.impedance_rayl == pytest.approx(330.1, abs=0.2)
    assert flight.flight_speed_m_s == pytest.approx(250.9, abs=0.1)


def test_vector_decomposition_matches_report_table_4(results):
    g = results["geometry"]
    faces = {f["face"]: f for f in g["faces"]}
    assert set(faces) == {"y0", "x0", "z0"}                       # window wall, aft end wall, floor
    expected = {"y0": (15.04, 55.6, 6.9, 0.463), "x0": (14.56, 46.6, 4.6, 0.375), "z0": (15.32, 76.8, 6.0, 0.163)}
    for key, (r, theta, area, share) in expected.items():
        assert faces[key]["distance_m"] == pytest.approx(r, abs=0.01)
        assert faces[key]["incidence_deg"] == pytest.approx(theta, abs=0.1)
        assert faces[key]["area_m2"] == pytest.approx(area)
        assert faces[key]["share"] == pytest.approx(share, abs=0.001)
    assert g["all_faces_delta_db"] == pytest.approx(3.3, abs=0.06)
    assert g["envelope_area_m2"] == pytest.approx(35.0) and g["volume_m3"] == pytest.approx(13.8)


def test_task_coordinates_put_the_engine_aft_outboard_and_below(params):
    """Task Figure 1: +x forward, +y inboard from the window wall, +z up. The engine lights the aft wall,
    the window wall and the floor, never the forward wall, the inboard wall or the ceiling."""
    source = np.asarray(params.engine["position"], float)
    lit = {face.key for face in compartment_faces(params.compartment["size"]) if incidence(face, source).lit}
    assert lit == {"x0", "y0", "z0"}
    assert source[0] < 0 and source[1] < 0 and source[2] < 0


def test_source_power_and_incident_spectrum_match_report(results):
    s = results["source"]
    assert s["acoustic_power_w"] == pytest.approx(138.0, abs=0.1)
    assert s["sound_power_level_db"] == pytest.approx(141.4, abs=0.05)
    assert s["bpf_hz"] == pytest.approx(690.0)
    assert s["incident_total_db"] == pytest.approx(101.2, abs=0.05)
    table5 = [86.8, 89.8, 92.8, 98.8, 91.0, 86.0, 81.0, 76.0]
    assert results["octave_table"]["incident_db"] == pytest.approx(table5, abs=0.15)   # report used base-2 centres
