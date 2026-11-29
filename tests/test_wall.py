"""Closed forms of report 3.4 and 6.1, and the transmission-loss building blocks."""
import numpy as np
import pytest

from cabinsim import wall


def test_characteristic_frequencies_match_report(results):
    cf = results["closed_form"]
    assert cf["longitudinal_wave_speed_m_s"] == pytest.approx(6480, abs=1)
    assert cf["ring_frequency_hz"] == pytest.approx(358, abs=1)
    assert cf["critical_band_hz"] == pytest.approx([2336, 2764], abs=2)
    assert cf["bay_f11_hz"] == pytest.approx(335, abs=1)
    assert cf["modal_density_per_hz"] == pytest.approx(0.46, abs=0.005)
    assert cf["cavity_limit_hz"] == pytest.approx(439, abs=1)


def test_mass_air_mass_frequency_of_report_6_1(flight):
    f0 = wall.mass_air_mass_frequency(6.28, 2.00, 0.125, flight.cabin.pressure_pa)
    assert f0 == pytest.approx(123, abs=1)


def test_two_medium_mass_law_limits(flight):
    f = np.array([1000.0])
    z = 413.0
    same = wall.two_medium_mass_law_db(f, 6.28, z, z)
    assert same == pytest.approx(20 * np.log10(6.28 * 1000) - 42.3, abs=0.2)      # 20 log(m f) - 42.4 at rho c = 413
    altitude = wall.two_medium_mass_law_db(f, 6.28, flight.outside.impedance_rayl, flight.cabin.impedance_rayl)
    assert altitude - same == pytest.approx(6.8, abs=0.2)                          # report 3.5: "about 7 dB"


def test_curvature_correction_is_linear_in_f_with_a_dip_at_the_ring_band():
    f = np.array([125.0 * 2 ** (n / 3) for n in range(-3, 6)])
    correction = wall.curvature_correction_db(f, 357.5, 8.0, 3.0)
    below = f < 357.5
    in_ring_band = (f / 2 ** (1 / 6) <= 357.5) & (357.5 < f * 2 ** (1 / 6))
    expected = np.where(below, 8.0 * (1 - f / 357.5), 0.0) - np.where(in_ring_band, 3.0, 0.0)
    assert correction == pytest.approx(expected)


def test_coincidence_shape_is_a_plateau_between_the_critical_frequencies():
    f = np.geomspace(500, 10000, 60)

    def field(x):
        return 20 * np.log10(np.asarray(x) * 6.28) - 40.0

    tl = wall.coincidence_shape_db(f, field, (2000.0, 2500.0), 7.0, 14.0)
    plateau = (f >= 2000) & (f <= 2500)
    assert np.ptp(tl[plateau]) == pytest.approx(0.0)
    assert tl[plateau][0] == pytest.approx(field(2000.0) - 7.0)
    assert tl[f <= 1000] == pytest.approx(field(f[f <= 1000]))


def test_sharp_double_wall_regions():
    f = np.array([50.0, 200.0, 1000.0])
    tl1, tl2, tlm = np.full(3, 20.0), np.full(3, 10.0), np.full(3, 25.0)
    tl = wall.sharp_double_wall_db(f, tl1, tl2, tlm, 100.0, 500.0, 0.125, 344.4)
    k = 2 * np.pi * 200.0 / 344.4
    assert tl == pytest.approx([25.0, 30.0 + 20 * np.log10(2 * k * 0.125), 36.0])
