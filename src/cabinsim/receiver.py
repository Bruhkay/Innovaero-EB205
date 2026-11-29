"""Level change between two ear positions in front of the finite window wall (task A5, reclined passenger).

The report's receiver equation (3.5) treats the wall as an infinite plate: the transmitted field is then a
plane wave and the level does not depend on where the head is, so the report could only assume a reclined
offset (AS-9: +2 dB). Here the window wall is the finite 3.0 x 2.3 m panel it is, and the change of level
from one ear position to another is computed in every band:

- up to `rayleigh_up_to`: Rayleigh integral of a baffled plane radiator   [LIT] Fahy & Gardonio (2007),
  Sound and Structural Vibration, ch. 3.  The wall velocity is that of the forced waves of a diffuse incident
  field (field incidence up to 78 deg, the assumption of the report's field-incidence TL). The waves are
  mutually incoherent and have the same amplitude (mass-controlled wall); the trace wavenumber of each is set
  by the outside air, the radiation by the cabin air.
- above it: the energy limit. The wall is a set of incoherent Lambert radiators and the mean square pressure
  at the ear is proportional to the solid angle the wall subtends there   [LIT] Kuttruff, Room Acoustics,
  (Lambert's law). The Rayleigh result converges to it at high frequency (tests/test_receiver.py).

Only the difference between two positions is used, so the constants of the Rayleigh integral, the incident
level and the transmission loss cancel. The same difference is applied to every variant   [ASM]: the trim
panel of a double wall carries the trace of the skin's forced waves.
"""
from __future__ import annotations

from functools import lru_cache

import numpy as np

GOLDEN_ANGLE = np.pi * (3.0 - np.sqrt(5.0))
BAND_SPREAD = 2.0 ** (np.array([-1.0, 0.0, 1.0]) / 9.0)    # three frequencies across a 1/3-octave band
MAX_SPACING_M = 0.05


def incidence_directions(count: int, max_incidence_deg: float) -> np.ndarray:
    """Tangential unit components (x, z) of `count` incidence directions of a diffuse field.

    Deterministic spiral, uniform in projected solid angle (density cos(theta) sin(theta)) up to the limit.
    """
    i = np.arange(count)
    sin_theta = np.sin(np.radians(max_incidence_deg)) * np.sqrt((i + 0.5) / count)
    phi = i * GOLDEN_ANGLE
    return np.stack([sin_theta * np.cos(phi), sin_theta * np.sin(phi)], axis=1)


def wall_grid(length_m: float, height_m: float, spacing_m: float) -> tuple[np.ndarray, np.ndarray, float]:
    """Cell centres (x, z) of the wall y = 0, x in [0, length], z in [0, height], and the cell area."""
    nx, nz = int(np.ceil(length_m / spacing_m)), int(np.ceil(height_m / spacing_m))
    x = (np.arange(nx) + 0.5) * length_m / nx
    z = (np.arange(nz) + 0.5) * height_m / nz
    gx, gz = np.meshgrid(x, z)
    return gx.ravel(), gz.ravel(), (length_m / nx) * (height_m / nz)


def rayleigh_mean_square(ear_m, frequency_hz: float, wall_m, outside_c: float, cabin_c: float,
                         directions: np.ndarray, points_per_wavelength: float) -> float:
    """Mean square pressure at the ear (relative units), averaged over the incident directions.

    p(ear) ~ sum over the wall of v(x, z) exp(-j k R) / R dS  with  v = exp(-j k_out (s_x x + s_z z)).
    """
    length, height = wall_m
    spacing = min(cabin_c / frequency_hz / points_per_wavelength, MAX_SPACING_M)
    x, z, area = wall_grid(length, height, spacing)
    ex, ey, ez = ear_m
    distance = np.sqrt((x - ex) ** 2 + ey ** 2 + (z - ez) ** 2)
    kernel = np.exp(-1j * 2 * np.pi * frequency_hz / cabin_c * distance) / distance * area
    k_out = 2 * np.pi * frequency_hz / outside_c
    velocity = np.exp(-1j * k_out * (np.outer(directions[:, 0], x) + np.outer(directions[:, 1], z)))
    return float(np.mean(np.abs(velocity @ kernel) ** 2))


def solid_angle(ear_m, wall_m, spacing_m: float = 0.005) -> float:
    """Solid angle [sr] the wall subtends at the ear: integral of cos(phi) / R^2 dS (2 pi for an infinite wall)."""
    x, z, area = wall_grid(wall_m[0], wall_m[1], spacing_m)
    ex, ey, ez = ear_m
    return float(np.sum(ey / ((x - ex) ** 2 + ey ** 2 + (z - ez) ** 2) ** 1.5) * area)


def energy_difference_db(ear_from_m, ear_to_m, wall_m) -> float:
    """Energy (Lambert) limit of the level change from one ear position to the other."""
    return 10 * np.log10(solid_angle(ear_to_m, wall_m) / solid_angle(ear_from_m, wall_m))


@lru_cache(maxsize=32)
def position_difference_db(frequencies_hz: tuple, ear_from_m: tuple, ear_to_m: tuple, wall_m: tuple,
                           outside_c: float, cabin_c: float, max_incidence_deg: float, directions: int,
                           rayleigh_up_to_hz: float, points_per_wavelength: float) -> tuple:
    """Level change [dB] in each band from `ear_from` to `ear_to` (positive = louder at `ear_to`)."""
    for ear in (ear_from_m, ear_to_m):
        if ear[1] <= 0:
            raise ValueError(f"ear {ear}: y (distance from the window wall) must be positive")
    dirs = incidence_directions(directions, max_incidence_deg)
    energy = energy_difference_db(ear_from_m, ear_to_m, wall_m)
    out = []
    for fc in frequencies_hz:
        if fc > rayleigh_up_to_hz:
            out.append(energy)
            continue
        args = (wall_m, outside_c, cabin_c, dirs, points_per_wavelength)
        to = sum(rayleigh_mean_square(ear_to_m, f, *args) for f in fc * BAND_SPREAD)
        frm = sum(rayleigh_mean_square(ear_from_m, f, *args) for f in fc * BAND_SPREAD)
        out.append(10 * np.log10(to / frm))
    return tuple(out)
