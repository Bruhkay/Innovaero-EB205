"""Headrest ANC (variant V3.1): loudspeakers near the head instead of an actuated trim panel.

The primary field is the same as for the active trim panel (the passive trim panel's radiation plus
a diffuse remainder, see simulation.py). Only the secondary path changes: each loudspeaker is a
monopole of volume velocity q = G H(w) V with a second-order high-pass H at the driver resonance,
radiating into free field:  p(r) = j w rho q exp(-j k r) / (4 pi r)   [LIT] Elliott (2001), Nelson & Elliott (1992).
Point coordinates are the trim-panel coordinates of plant.py (z = distance into the cabin).
"""
from __future__ import annotations

import numpy as np

from .plant import TrimPanelPlant

SPEAKER_Q_FACTOR = 0.7


class HeadrestPlant:
    """Same interface as TrimPanelPlant: frequency_responses(f, points) -> (primary, secondary)."""

    def __init__(self, trim_plant: TrimPanelPlant, speaker_positions_m: np.ndarray, gain_m3_s_per_v: float,
                 resonance_hz: float):
        self.trim_plant = trim_plant
        self.air = trim_plant.air
        self.speakers = np.asarray(speaker_positions_m, float)
        self.gain = gain_m3_s_per_v
        self.resonance_hz = resonance_hz

    def speaker_response(self, frequency_hz: float) -> complex:
        """Second-order high-pass H(w) of the driver (volume velocity per volt, normalised)."""
        x = max(frequency_hz, 1e-3) / self.resonance_hz
        return -x**2 / (1 - x**2 + 1j * x / SPEAKER_Q_FACTOR)

    def frequency_responses(self, frequencies_hz: np.ndarray, points_m: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        primary, _ = self.trim_plant.frequency_responses(frequencies_hz, points_m)
        distance = np.linalg.norm(points_m[:, None, :] - self.speakers[None, :, :], axis=-1)     # (n_points, n_spk)
        secondary = np.zeros((len(frequencies_hz), len(points_m), len(self.speakers)), complex)
        rho, c = self.air.density_kg_m3, self.air.sound_speed_m_s
        for n, frequency in enumerate(frequencies_hz):
            omega = 2 * np.pi * max(frequency, 1e-3)
            q = self.gain * self.speaker_response(frequency)
            secondary[n] = 1j * omega * rho * q * np.exp(-1j * omega / c * distance) / (4 * np.pi * distance)
        return primary, secondary
