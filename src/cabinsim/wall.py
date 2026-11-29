"""Sidewall transmission loss: the closed forms and the single- and double-wall method of the report
(sections 3.4, 3.5 and 6.1). TL values are intensity ratios: TL = -10 log10(I_transmitted / I_incident).
"""
from __future__ import annotations

import numpy as np

from .metrics import band_edges_hz


# ------------------------------------------------------------------ closed forms   [report 3.4, 6.1]
def bending_stiffness(youngs_modulus_pa: float, thickness_m: float, poisson_ratio: float) -> float:
    """D = E t^3 / (12 (1 - nu^2))   [N m]."""
    return youngs_modulus_pa * thickness_m**3 / (12 * (1 - poisson_ratio**2))


def longitudinal_wave_speed(youngs_modulus_pa: float, density_kg_m3: float, poisson_ratio: float) -> float:
    """c_L = sqrt(E / (rho (1 - nu^2)))   [m/s]."""
    return float(np.sqrt(youngs_modulus_pa / (density_kg_m3 * (1 - poisson_ratio**2))))


def ring_frequency(longitudinal_speed_m_s: float, radius_m: float) -> float:
    """f_r = c_L / (2 pi a)   [Hz]: below it the curvature of the shell stiffens it."""
    return longitudinal_speed_m_s / (2 * np.pi * radius_m)


def coincidence_frequency(sound_speed_m_s: float, surface_mass_kg_m2: float, bending_stiffness_nm: float) -> float:
    """f_c = c^2 / (2 pi) sqrt(m'' / D)   [Hz]: the bending wave is as fast as the sound wave."""
    return sound_speed_m_s**2 / (2 * np.pi) * np.sqrt(surface_mass_kg_m2 / bending_stiffness_nm)


def bay_fundamental_frequency(bending_stiffness_nm: float, surface_mass_kg_m2: float,
                              frame_pitch_m: float, stringer_pitch_m: float) -> float:
    """f_11 = (pi / 2) sqrt(D / m'') (1/a^2 + 1/b^2)   [Hz], flat simply supported bay."""
    return float(np.pi / 2 * np.sqrt(bending_stiffness_nm / surface_mass_kg_m2)
                 * (1 / frame_pitch_m**2 + 1 / stringer_pitch_m**2))


def modal_density(area_m2: float, surface_mass_kg_m2: float, bending_stiffness_nm: float) -> float:
    """n(f) = (S / 2) sqrt(m'' / D)   [modes per Hz], flat plate; independent of frequency."""
    return float(area_m2 / 2 * np.sqrt(surface_mass_kg_m2 / bending_stiffness_nm))


def mass_air_mass_frequency(mass_1_kg_m2: float, mass_2_kg_m2: float, gap_m: float, gas_pressure_pa: float,
                            heat_capacity_ratio: float = 1.4) -> float:
    """f0 = (1 / 2 pi) sqrt( gamma p (m1 + m2) / (d m1 m2) )   [Hz], double-wall resonance (gamma p = rho c^2)."""
    stiffness = heat_capacity_ratio * gas_pressure_pa / gap_m
    return float(np.sqrt(stiffness * (mass_1_kg_m2 + mass_2_kg_m2) / (mass_1_kg_m2 * mass_2_kg_m2)) / (2 * np.pi))


def cavity_limit_frequency(sound_speed_m_s: float, gap_m: float) -> float:
    """f_l = c / (2 pi d)   [Hz]: above it the cavity no longer acts as a simple spring (Sharp 1978)."""
    return sound_speed_m_s / (2 * np.pi * gap_m)


# ------------------------------------------------------------------ transmission loss
def two_medium_mass_law_db(frequency_hz: np.ndarray, surface_mass_kg_m2: float,
                           impedance_1_rayl: float, impedance_2_rayl: float) -> np.ndarray:
    """TL0 = 10 log10[ ((Z1 + Z2)^2 + (w m'')^2) / (4 Z1 Z2) ]   [report 3.5]

    Normal incidence on a limp wall between two different airs (continuity of pressure and velocity).
    With Z1 = Z2 it is the familiar 20 log10(m'' f) - 42.4 dB.
    """
    omega = 2 * np.pi * np.asarray(frequency_hz, float)
    z1, z2 = impedance_1_rayl, impedance_2_rayl
    return 10 * np.log10(((z1 + z2) ** 2 + (omega * surface_mass_kg_m2) ** 2) / (4 * z1 * z2))


def curvature_correction_db(frequency_hz: np.ndarray, ring_frequency_hz: float, stiffening_db: float,
                            dip_db: float) -> np.ndarray:
    """First-order curvature correction of report 3.4 (after Szechenyi 1971 and Koval 1976).

    f < f_r:  + stiffening (1 - f / f_r)  (linear in f, zero at f_r)
    in the 1/3-octave band that holds f_r:  - dip
    """
    f = np.asarray(frequency_hz, float)
    lower, upper = band_edges_hz(f)
    stiffening = np.where(f < ring_frequency_hz, stiffening_db * (1 - f / ring_frequency_hz), 0.0)
    dip = np.where((ring_frequency_hz >= lower) & (ring_frequency_hz < upper), dip_db, 0.0)
    return stiffening - dip


def coincidence_shape_db(frequency_hz: np.ndarray, field_tl_db, critical_band_hz: tuple[float, float],
                         dip_db: float, slope_db_per_octave: float) -> np.ndarray:
    """TL of the orthotropic skin around and above coincidence (report 3.4: a plateau over the band).

    `field_tl_db(f)` is the field-incidence mass law of the skin; fc1 < fc2 are the critical frequencies of
    the two principal stiffnesses. Shape (Sharp-type; dip and slope fitted to report Table 5):
      f <= fc1/2          field mass law
      fc1/2 < f < fc1     straight line (in log f) down to TL_c = TL_field(fc1) - dip
      fc1 <= f <= fc2     TL_c (plateau)
      f > fc2             TL_c + slope log2(f / fc2)
    """
    f = np.asarray(frequency_hz, float)
    fc1, fc2 = sorted(critical_band_hz)
    tl = np.asarray(field_tl_db(f), float).copy()
    start = float(field_tl_db(np.array([fc1 / 2]))[0])
    plateau = float(field_tl_db(np.array([fc1]))[0]) - dip_db
    falling = (f > fc1 / 2) & (f < fc1)
    tl[falling] = start + (plateau - start) * np.log2(f[falling] / (fc1 / 2))
    tl[(f >= fc1) & (f <= fc2)] = plateau
    above = f > fc2
    tl[above] = plateau + slope_db_per_octave * np.log2(f[above] / fc2)
    return tl


def sharp_double_wall_db(frequency_hz: np.ndarray, tl_outer: np.ndarray, tl_inner: np.ndarray,
                         tl_combined: np.ndarray, mass_air_mass_hz: float, limit_hz: float,
                         gap_m: float, sound_speed_m_s: float) -> np.ndarray:
    """Double wall after Sharp (1978)   [report 6.1, ref. 19]

    f < f0:        TL of one leaf with the combined mass m1 + m2
    f0 <= f < fl:  TL1 + TL2 + 20 log10(2 k d),  k = 2 pi f / c
    f >= fl:       TL1 + TL2 + 6   (absorbent in the cavity)
    """
    f = np.asarray(frequency_hz, float)
    k = 2 * np.pi * f / sound_speed_m_s
    coupled = tl_outer + tl_inner + 20 * np.log10(2 * k * gap_m)
    return np.where(f < mass_air_mass_hz, tl_combined, np.where(f < limit_hz, coupled, tl_outer + tl_inner + 6.0))


def band_gain_db(frequency_hz: np.ndarray, gain_db: float, band_hz: tuple[float, float]) -> np.ndarray:
    """`gain_db` in the 1/3-octave bands whose centre lies in [low, high] (nominal centres, 2 % tolerance), else 0."""
    f = np.asarray(frequency_hz, float)
    low, high = band_hz
    return np.where((f >= low * 0.98) & (f <= high * 1.02), gain_db, 0.0)
