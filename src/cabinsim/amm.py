"""Membrane acoustic metamaterial (AMM) on the trim leaf: its TL gain computed instead of assumed (variant V2).

The report (AS-10) adds a flat +8 dB over 80-200 Hz "from the metamaterial literature". Here the AMM is what
it physically is, an array of small resonators (membrane + mass) bonded to the trim panel. Their effect on the
trim is a frequency-dependent dynamic mass   [LIT] base-excited single-degree-of-freedom resonator, Den Hartog,
Mechanical Vibrations; tuned resonators on panels: Claeys et al. (2013), J. Sound Vib. 332; membrane-type
AMM as a dynamic mass: Yang et al. (2008), Phys. Rev. Lett. 101, 204301:

    M_res(w) = m_r w_r^2 (1 + j eta) / (w_r^2 (1 + j eta) - w^2)
    trim leaf:  m2_eff(w) = m2 + m_static + M_res(w),   m_static = (1 - resonant_fraction) m_AMM

Well below w_r the whole AMM mass moves with the trim, at w_r the trim is held back strongly, well above it
the resonating part decouples (and just above w_r it even pushes the trim: the dip of every resonator).

The gain is the change of the double-wall TL when the AMM is added, from a transfer-matrix model of the
skin | air cavity | trim build-up (limp leaves, normal-incidence matrices averaged over field incidence up to
78 deg, the assumption behind the report's field-incidence TL)   [LIT] Fahy & Gardonio (2007), ch. 4;
Allard & Atalla (2009), Propagation of Sound in Porous Media, ch. 11. Only the difference is used, so the
report's own wall TL (Sharp) stays the reference, as the reclined comparison does in receiver.py.
"""
from __future__ import annotations

import numpy as np

BAND_POINTS = 2.0 ** (np.arange(-2, 3) / 15.0)        # five frequencies across a 1/3-octave band


def resonator_dynamic_mass(frequency_hz, resonant_mass_kg_m2: float, tuning_hz: float, loss_factor: float):
    """Dynamic mass [kg/m^2] of resonators of total mass m_r tuned to f_r, felt by the panel they sit on."""
    omega = 2 * np.pi * np.asarray(frequency_hz, float)
    stiffness = (2 * np.pi * tuning_hz) ** 2 * (1 + 1j * loss_factor)
    return resonant_mass_kg_m2 * stiffness / (stiffness - omega**2)


def miki_absorber(frequency_hz, flow_resistivity: float, density: float, sound_speed: float):
    """Characteristic impedance and complex wavenumber of a fibrous absorber (equivalent fluid, e^{jwt})
    [LIT] Miki (1990), J. Acoust. Soc. Jpn. (E) 11, a corrected Delany & Bazley (1970) model."""
    f = np.asarray(frequency_hz, float)
    x = density * f / flow_resistivity
    impedance = density * sound_speed * (1 + 0.0699 * x**-0.632 - 1j * 0.107 * x**-0.632)
    wavenumber = 2 * np.pi * f / sound_speed * (1 + 0.109 * x**-0.618 - 1j * 0.160 * x**-0.618)
    return impedance, wavenumber


def _fluid_layer(impedance, wavenumber, trace_wavenumber, thickness: float):
    """Transfer matrix (p, v) of a fluid layer for a given trace wavenumber (oblique incidence)."""
    ky = np.sqrt(wavenumber**2 - trace_wavenumber**2 + 0j)
    ky = np.where(ky.imag > 0, -ky, ky)                         # decaying branch for e^{jwt}
    z = impedance * wavenumber / ky
    return np.cos(ky * thickness), 1j * z * np.sin(ky * thickness), 1j * np.sin(ky * thickness) / z, np.cos(ky * thickness)


def _product(a, b):
    return (a[0] * b[0] + a[1] * b[2], a[0] * b[1] + a[1] * b[3], a[2] * b[0] + a[3] * b[2], a[2] * b[1] + a[3] * b[3])


def double_wall_transmission(frequency_hz, mass_1, mass_2, gap_m: float, density: float, sound_speed: float,
                             max_incidence_deg: float, blanket_m: float = 0.0, flow_resistivity: float | None = None,
                             angles: int = 60) -> np.ndarray:
    """Field-incidence transmission coefficient of skin | blanket | air | trim, the same air outside both leaves.

    `mass_2` may be complex and frequency dependent (array of the shape of `frequency_hz`). Limp leaves
    M = [[1, j w m], [0, 1]]; fluid layers with the trace wavenumber k sin(theta) (the blanket, against the
    skin, as an equivalent fluid after Miki); p_t / p_i = 2 / (T11 + T12 / Z' + Z' T21 + T22), Z' = rho c / cos(theta);
    tau is averaged over the angles with the weight sin(theta) cos(theta).
    """
    f = np.asarray(frequency_hz, float)[:, None]
    m2 = np.broadcast_to(np.asarray(mass_2), np.asarray(frequency_hz).shape)[:, None]
    theta = (np.arange(angles) + 0.5) / angles * np.radians(max_incidence_deg)
    sin_t, cos_t = np.sin(theta)[None, :], np.cos(theta)[None, :]
    omega = 2 * np.pi * f
    k0 = omega / sound_speed
    trace = k0 * sin_t
    one, zero = np.ones_like(omega * sin_t, complex), np.zeros_like(omega * sin_t, complex)
    total = (one, 1j * omega * mass_1 * one, zero, one)
    blanket = min(max(blanket_m, 0.0), gap_m)
    if blanket > 0:
        impedance, wavenumber = miki_absorber(f, flow_resistivity, density, sound_speed)
        total = _product(total, _fluid_layer(impedance, wavenumber, trace, blanket))
    total = _product(total, _fluid_layer(density * sound_speed + 0j, k0 + 0j, trace, gap_m - blanket))
    total = _product(total, (one, 1j * omega * m2, zero, one))
    z = density * sound_speed / cos_t
    tau = np.abs(2 / (total[0] + total[1] / z + z * total[2] + total[3])) ** 2
    weight = sin_t * cos_t
    return np.sum(tau * weight, axis=1) / np.sum(weight)


def amm_gain_db(frequencies_hz, mass_1: float, mass_2: float, amm_mass: float, resonant_fraction: float,
                tuning_hz, loss_factor: float, gap_m: float, density: float, sound_speed: float,
                max_incidence_deg: float, limit_hz: float, blanket_m: float = 0.0,
                flow_resistivity: float | None = None) -> np.ndarray:
    """TL gain [dB] per band from adding the AMM (mass `amm_mass`, a share of it resonating) to the trim leaf.

    `tuning_hz` is one frequency or several (cell families with equal shares of the resonating mass).
    Below the cavity limit f_l (Sharp 1978: the cavity acts as a spring) the transfer-matrix double wall,
    with the blanket in the cavity, is used. Above it the report's Sharp model treats the absorbent cavity as
    decoupling the leaves (TL1 + TL2 + 6), so the gain is the change of the trim leaf's own mass law, with |m2_eff|.
    """
    centres = np.asarray(frequencies_hz, float)
    points = (centres[:, None] * BAND_POINTS[None, :]).ravel()
    tunings = np.atleast_1d(np.asarray(tuning_hz, float))
    resonant = resonant_fraction * amm_mass
    dynamic = sum(resonator_dynamic_mass(points, resonant / len(tunings), t, loss_factor) for t in tunings)
    with_amm = mass_2 + (amm_mass - resonant) + dynamic
    args = (gap_m, density, sound_speed, max_incidence_deg, blanket_m, flow_resistivity)
    tau_with = double_wall_transmission(points, mass_1, with_amm, *args).reshape(len(centres), -1).mean(axis=1)
    tau_without = double_wall_transmission(points, mass_1, mass_2, *args).reshape(len(centres), -1).mean(axis=1)
    coupled = 10 * np.log10(tau_without / tau_with)
    impedance = density * sound_speed
    omega = 2 * np.pi * points
    leaf_with = (4 * impedance**2 + (omega * np.abs(with_amm)) ** 2) / (4 * impedance**2)
    leaf_without = (4 * impedance**2 + (omega * mass_2) ** 2) / (4 * impedance**2)
    decoupled = 10 * np.log10((leaf_with / leaf_without).reshape(len(centres), -1).mean(axis=1))
    return np.where(centres < limit_hz, coupled, decoupled)
