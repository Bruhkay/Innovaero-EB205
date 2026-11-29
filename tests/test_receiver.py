"""Reclined passenger (task A5): level change between two ear positions in front of the finite window wall."""
import numpy as np
import pytest

from cabinsim import receiver

WALL = (3.0, 2.3)


def test_solid_angle_limits():
    near = receiver.solid_angle((1.5, 0.005, 1.15), WALL, spacing_m=0.002)
    assert near == pytest.approx(2 * np.pi, rel=0.01)                   # an ear on the wall sees a half space
    far = receiver.solid_angle((1.5, 50.0, 1.15), WALL)
    assert far == pytest.approx(WALL[0] * WALL[1] / 50.0 ** 2, rel=0.01)  # far away: S / r^2


def test_same_position_gives_no_change():
    ear = (0.5, 1.4, 1.2)
    delta = receiver.position_difference_db((63.0, 500.0, 4000.0), ear, ear, WALL, 295.1, 344.4, 78.0, 40, 2000.0, 6.0)
    assert delta == pytest.approx((0.0, 0.0, 0.0), abs=1e-9)


def test_closer_to_the_wall_is_louder():
    delta = receiver.position_difference_db((250.0, 1000.0), (1.5, 1.4, 1.15), (1.5, 0.5, 1.15), WALL,
                                            295.1, 344.4, 78.0, 80, 2000.0, 6.0)
    assert all(d > 2.0 for d in delta)


def test_rayleigh_converges_to_the_energy_limit():
    seated, lying = (0.5, 1.4, 1.2), (0.3, 1.4, 0.65)
    delta = receiver.position_difference_db((1600.0, 2500.0, 4000.0), seated, lying, WALL, 295.1, 344.4, 78.0,
                                            160, 5000.0, 6.0)
    energy = receiver.energy_difference_db(seated, lying, WALL)
    assert delta == pytest.approx([energy] * 3, abs=0.3)


def test_reclined_spectra_are_the_seated_ones_plus_the_change(results):
    reclined = results["reclined"]
    delta = np.asarray(reclined["delta_db"])
    assert len(delta) == len(results["bands_hz"])
    assert np.ptp(delta) > 0.1                                              # computed per band, not a flat offset
    for name, solution in results["solutions"].items():
        diff = np.asarray(reclined["solutions"][name]["total_db"]) - np.asarray(solution["seated"]["total_db"])
        assert diff == pytest.approx(delta)


def test_ear_on_or_behind_the_wall_is_rejected():
    with pytest.raises(ValueError):
        receiver.position_difference_db((500.0,), (0.5, 1.4, 1.2), (0.5, 0.0, 1.2), WALL, 295.1, 344.4, 78.0, 10,
                                        2000.0, 6.0)
