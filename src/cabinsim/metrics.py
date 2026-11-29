"""Level arithmetic and single-number ratings: dB(A), SIL, NC, RC Mark II and ISO 532-1 loudness (report 2, Table 9)."""
from __future__ import annotations

import numpy as np

REFERENCE_PRESSURE_PA = 20e-6      # [LIT] ISO 1683: p0 = 20 uPa in air
REFERENCE_POWER_W = 1e-12          # [LIT] ISO 1683: W0 = 1 pW
SIL_OCTAVES_HZ = (500, 1000, 2000, 4000)


def pressure_level_db(p_rms_pa: np.ndarray | float) -> np.ndarray:
    """Lp = 20 log10(p_rms / p0),  p0 = 20 uPa   [LIT] ISO 1683."""
    return 20 * np.log10(np.asarray(p_rms_pa, float) / REFERENCE_PRESSURE_PA)


def mean_square_from_level(level_db: np.ndarray | float) -> np.ndarray:
    """Inverse of `pressure_level_db`: p^2 = p0^2 10^(L/10)   [Pa^2]."""
    return REFERENCE_PRESSURE_PA**2 * 10 ** (np.asarray(level_db, float) / 10)


def power_level_db(power_w: np.ndarray | float) -> np.ndarray:
    """Lw = 10 log10(W / 1 pW)   [LIT] ISO 1683."""
    return 10 * np.log10(np.asarray(power_w, float) / REFERENCE_POWER_W)


def db_sum(levels_db: np.ndarray, axis: int | None = None) -> np.ndarray:
    """Energetic sum L_tot = 10 log10( sum_i 10^(L_i/10) )   [report 2]."""
    return 10 * np.log10(np.sum(10 ** (np.asarray(levels_db, float) / 10), axis=axis))


def exact_band_centres(nominal_hz: np.ndarray) -> np.ndarray:
    """Exact 1/3-octave mid-band frequencies 1000 * 10^(n/10) for nominal centres (base ten)   [LIT] IEC 61260-1:2014."""
    n = np.round(10 * np.log10(np.asarray(nominal_hz, float) / 1000.0))
    return 1000.0 * 10 ** (n / 10)


def band_edges_hz(centres_hz: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """1/3-octave band edges f_c / 2^(1/6) and f_c * 2^(1/6)   [LIT] IEC 61260-1 (base-2)."""
    centres = np.asarray(centres_hz, float)
    return centres / 2 ** (1 / 6), centres * 2 ** (1 / 6)


def a_weighting_db(frequency_hz: np.ndarray) -> np.ndarray:
    """A-weighting A(f) in dB   [LIT] IEC 61672-1:2013, eq. (E.6).

    R_A(f) = 12194^2 f^4 / ((f^2 + 20.6^2) sqrt((f^2 + 107.7^2)(f^2 + 737.9^2)) (f^2 + 12194^2))
    A(f)   = 20 log10(R_A) + 2.00
    """
    f2 = np.asarray(frequency_hz, float) ** 2
    ra = (12194.0**2 * f2**2) / ((f2 + 20.6**2) * np.sqrt((f2 + 107.7**2) * (f2 + 737.9**2)) * (f2 + 12194.0**2))
    return 20 * np.log10(ra) + 2.00


def third_octaves_to_octaves(centres_hz: np.ndarray, levels_db: np.ndarray,
                             octave_centres_hz: tuple[int, ...] = (63, 125, 250, 500, 1000, 2000, 4000)) -> dict[int, float]:
    """Combine the three 1/3-octave bands inside each octave energetically.

    Returns {octave centre: level in dB}; an octave with no bands gets -inf.
    """
    centres = np.asarray(centres_hz, float)
    levels = np.asarray(levels_db, float)
    result = {}
    for octave in octave_centres_hz:
        inside = (centres > octave / 2**0.5) & (centres < octave * 2**0.5)
        result[octave] = float(db_sum(levels[inside])) if inside.any() else -np.inf
    return result


def speech_interference_level(centres_hz: np.ndarray, levels_db: np.ndarray) -> float:
    """SIL = (L500 + L1000 + L2000 + L4000) / 4, octave levels   [LIT] ISO 9921, ANSI S3.14 (report 2)."""
    octaves = third_octaves_to_octaves(centres_hz, levels_db)
    return float(np.mean([octaves[f] for f in SIL_OCTAVES_HZ]))


def a_weighted_level(centres_hz: np.ndarray, levels_db: np.ndarray) -> float:
    """L_A = 10 log10( sum 10^((L_i + A(f_i))/10) )  [dB(A)]."""
    return float(db_sum(np.asarray(levels_db) + a_weighting_db(centres_hz)))


def overall_level(levels_db: np.ndarray) -> float:
    """Unweighted overall level (OASPL) of a band spectrum [dB]."""
    return float(db_sum(levels_db))


# ------------------------------------------------------------------ NC, RC Mark II, loudness (report Table 9)
NC_OCTAVES_HZ = (63, 125, 250, 500, 1000, 2000, 4000, 8000)
# ANSI/ASA S12.2-2019 NC curves, octave bands 63 Hz ... 8 kHz   [LIT]
NC_CURVES = {15: [47, 36, 29, 22, 17, 14, 12, 11], 20: [51, 40, 33, 26, 22, 19, 17, 16],
             25: [54, 44, 37, 31, 27, 24, 22, 21], 30: [57, 48, 41, 35, 31, 29, 28, 27],
             35: [60, 52, 45, 40, 36, 34, 33, 32], 40: [64, 56, 50, 45, 41, 39, 38, 37],
             45: [67, 60, 54, 49, 46, 44, 43, 42], 50: [71, 64, 58, 54, 51, 49, 48, 47],
             55: [74, 67, 62, 58, 56, 54, 53, 52], 60: [77, 71, 67, 63, 61, 59, 58, 57],
             65: [80, 75, 71, 68, 66, 64, 63, 62], 70: [83, 79, 75, 72, 71, 70, 69, 68]}


def octave_levels(centres_hz: np.ndarray, levels_db: np.ndarray) -> dict[int, float]:
    """Octave levels 63 Hz ... 8 kHz from 1/3-octave levels (missing octaves are -inf)."""
    return third_octaves_to_octaves(centres_hz, levels_db, NC_OCTAVES_HZ)


def noise_criterion(centres_hz: np.ndarray, levels_db: np.ndarray) -> dict:
    """NC rating (ANSI/ASA S12.2): the lowest curve no octave exceeds, in steps of 5.   [LIT]

    Also the controlling octave and a continuous NC (linear interpolation between curves, the
    largest over all octaves). Octaves that are not in the band range (e.g. 8 kHz) are skipped.
    """
    octaves = octave_levels(centres_hz, levels_db)
    keys = sorted(NC_CURVES)
    used = [(i, f, level) for i, (f, level) in enumerate(octaves.items()) if np.isfinite(level)]
    rating = next((k for k in keys if all(level <= NC_CURVES[k][i] for i, _, level in used)), None)
    continuous = []
    for i, _, level in used:
        value = None
        for k0, k1 in zip(keys[:-1], keys[1:]):
            c0, c1 = NC_CURVES[k0][i], NC_CURVES[k1][i]
            if level <= c1:
                value = k0 + (level - c0) / (c1 - c0) * 5
                break
        continuous.append(value if value is not None else 70 + level - NC_CURVES[70][i])
    worst = int(np.argmax(continuous))
    return dict(nc=rating if rating is not None else ">70", nc_band_hz=used[worst][1],
                nc_continuous=float(continuous[worst]))


def room_criterion(centres_hz: np.ndarray, levels_db: np.ndarray) -> dict:
    """Room criterion RC with an R / H / N tag, as used in the report (Table 9, section 6.3).   [LIT]

    RC = mean(L500, L1000, L2000); reference line -5 dB/octave through RC at 1 kHz.
    R (rumble): an octave at or below 500 Hz more than 5 dB above the line; H (hiss): an octave at or above
    1 kHz more than 3 dB above it; otherwise N (neutral). These are the tag rules of the original RC method
    (Blazier 1981), which the report states in 6.3 ("the 63 Hz octave stands about 6 dB above the reference").
    RC Mark II (ANSI/ASA S12.2) rates the spectral balance with a quality-assessment index instead.
    """
    octaves = octave_levels(centres_hz, levels_db)
    freqs = np.array([f for f, v in octaves.items() if np.isfinite(v)], float)
    values = np.array([v for v in octaves.values() if np.isfinite(v)])
    rc = float(np.mean([octaves[500], octaves[1000], octaves[2000]]))
    deviation = values - (round(rc) + 5 * np.log2(1000 / freqs))
    tag = "R" if np.any(deviation[freqs <= 500] > 5) else ("H" if np.any(deviation[freqs >= 1000] > 3) else "N")
    return dict(rc=int(round(rc)), rc_tag=tag)


ISO532_THIRDS_HZ = (25, 31.5, 40, 50, 63, 80, 100, 125, 160, 200, 250, 315, 400, 500, 630, 800, 1000,
                    1250, 1600, 2000, 2500, 3150, 4000, 5000, 6300, 8000, 10000, 12500)


def loudness_sone(centres_hz: np.ndarray, levels_db: np.ndarray, field: str = "free") -> float:
    """Stationary loudness N [sone] after ISO 532-1 (Zwicker), via the `mosqito` package.   [LIT]

    ISO 532-1 takes 1/3-octave levels 25 Hz ... 12.5 kHz; bands outside the model's range are set to
    -60 dB. For broadband spectra (all bands filled, as in a cabin) this equals mosqito's time-signal route;
    for a single pure tone the time-signal route is higher because real band filters leak into the
    neighbouring bands. Returns NaN when mosqito is not installed.
    """
    try:
        from mosqito.sq_metrics.loudness.loudness_zwst._main_loudness import _main_loudness
        from mosqito.sq_metrics.loudness.loudness_zwst._calc_slopes import _calc_slopes
    except ImportError:
        return float("nan")
    full = np.full(len(ISO532_THIRDS_HZ), -60.0)
    for i, f in enumerate(ISO532_THIRDS_HZ):
        match = np.isclose(np.asarray(centres_hz, float), f, rtol=0.02)
        if match.any():
            full[i] = max(float(np.asarray(levels_db, float)[match][0]), -60.0)
    total, _ = _calc_slopes(_main_loudness(full, field))
    return float(np.squeeze(total))
