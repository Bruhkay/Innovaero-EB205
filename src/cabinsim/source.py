"""Engine noise source (report 3.2) and the incident level on the outer shell (report 3.3)."""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .metrics import band_edges_hz, power_level_db

# p0^2 / I0 = (20e-6)^2 / 1e-12 = 400 Pa s/m: the "400" in the Lp,ext formula   [LIT] ISO 1683
REFERENCE_IMPEDANCE_RAYL = 400.0


def acoustic_power_w(efficiency: float, thrust_n: float, flight_speed_m_s: float) -> float:
    """W = eta F U   [report 3.2]: a share eta of the propulsive power is radiated as sound."""
    return efficiency * thrust_n * flight_speed_m_s


def blade_passage_frequency(blades: int, n1_rpm: float) -> float:
    """BPF = B N1 / 60   [Hz]."""
    return blades * n1_rpm / 60.0


@dataclass(frozen=True)
class EngineSpectrum:
    """Sound power of the engine per 1/3-octave band [W], split into broadband and the BPF tone."""
    frequencies_hz: np.ndarray       # exact band centres
    broadband_w: np.ndarray
    tonal_w: np.ndarray
    bpf_hz: float
    total_power_w: float

    @property
    def band_power_w(self) -> np.ndarray:
        return self.broadband_w + self.tonal_w

    @property
    def sound_power_level_db(self) -> float:
        return float(power_level_db(self.total_power_w))


def engine_spectrum(frequencies_hz: np.ndarray, engine_cfg: dict, flight_speed_m_s: float) -> EngineSpectrum:
    """Shape of report 3.2, scaled so the bands hold the total sound power W.

    relative level  L(f) = s_below log2(f / f_peak)  for f <= f_peak,  s_above log2(f / f_peak) above it
    BPF band        L += tone_level  (the extra power is the tone)
    """
    f = np.asarray(frequencies_hz, float)
    octaves = np.log2(f / engine_cfg["spectrum_peak_frequency"])
    relative_db = np.where(octaves <= 0, engine_cfg["spectrum_slope_below"] * octaves,
                           engine_cfg["spectrum_slope_above"] * octaves)
    broadband = 10 ** (relative_db / 10)
    bpf = blade_passage_frequency(engine_cfg["fan_blades"], engine_cfg["n1_speed"])
    lower, upper = band_edges_hz(f)
    in_band = (bpf >= lower) & (bpf < upper)
    tonal = np.where(in_band, broadband * (10 ** (engine_cfg["tone_level"] / 10) - 1), 0.0)
    power = acoustic_power_w(engine_cfg["acoustic_efficiency"], engine_cfg["cruise_thrust"], flight_speed_m_s)
    scale = power / (broadband.sum() + tonal.sum())
    return EngineSpectrum(frequencies_hz=f, broadband_w=broadband * scale, tonal_w=tonal * scale, bpf_hz=bpf,
                          total_power_w=power)


def free_field_level_db(power_level_db_: np.ndarray, distance_m: float, impedance_rayl: float) -> np.ndarray:
    """Lp,ext = Lw - 10 log10(4 pi r^2) + 10 log10(Z_outside / 400)   [report 3.3]

    Free-field spherical spreading of a point source (no reflections, task notes). The last term turns the
    intensity into a pressure level in the thin outside air (p^2 = I rho c).
    """
    return (np.asarray(power_level_db_, float) - 10 * np.log10(4 * np.pi * distance_m**2)
            + 10 * np.log10(impedance_rayl / REFERENCE_IMPEDANCE_RAYL))
