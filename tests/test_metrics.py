"""Ratings of report section 2 and Table 9."""
import numpy as np
import pytest

from cabinsim import metrics
from cabinsim.auralisation import broadband_noise

BANDS = np.array([25, 31.5, 40, 50, 63, 80, 100, 125, 160, 200, 250, 315, 400, 500, 630, 800, 1000, 1250, 1600,
                  2000, 2500, 3150, 4000, 5000, 6300, 8000, 10000.0])


def test_a_weighting_reference_values():
    assert metrics.a_weighting_db(np.array([1000.0]))[0] == pytest.approx(0.0, abs=0.01)
    assert metrics.a_weighting_db(np.array([100.0]))[0] == pytest.approx(-19.1, abs=0.1)
    assert metrics.a_weighting_db(np.array([63.0]))[0] == pytest.approx(-26.2, abs=0.1)


def test_exact_band_centres():
    exact = metrics.exact_band_centres(BANDS)
    assert exact[BANDS == 1000][0] == 1000.0
    assert exact[BANDS == 31.5][0] == pytest.approx(31.62, abs=0.01)


def test_sil_is_the_mean_of_four_octaves():
    levels = np.full(len(BANDS), 40.0)
    octave = 40 + 10 * np.log10(3)
    assert metrics.speech_interference_level(BANDS, levels) == pytest.approx(octave)


def test_nc_and_rc_on_an_nc_curve():
    octave_nc50 = dict(zip(metrics.NC_OCTAVES_HZ, metrics.NC_CURVES[50]))
    levels = np.array([octave_nc50[min(metrics.NC_OCTAVES_HZ, key=lambda o: abs(np.log2(b / o)))] - 10 * np.log10(3)
                       for b in BANDS])
    nc = metrics.noise_criterion(BANDS, levels)
    assert nc["nc"] == 50 and nc["nc_continuous"] == pytest.approx(50.0, abs=0.2)
    rc = metrics.room_criterion(BANDS, levels)
    assert rc["rc"] == round(np.mean([octave_nc50[500], octave_nc50[1000], octave_nc50[2000]]))


def test_rc_tags_follow_the_stated_rule():
    flat = {f: 40.0 + 5 * np.log2(1000 / f) for f in metrics.NC_OCTAVES_HZ}     # exactly on the reference line
    def spectrum(octaves):
        return np.array([octaves[min(metrics.NC_OCTAVES_HZ, key=lambda o: abs(np.log2(b / o)))] - 10 * np.log10(3)
                         for b in BANDS])
    assert metrics.room_criterion(BANDS, spectrum(flat))["rc_tag"] == "N"
    assert metrics.room_criterion(BANDS, spectrum({**flat, 63: flat[63] + 6}))["rc_tag"] == "R"
    assert metrics.room_criterion(BANDS, spectrum({**flat, 4000: flat[4000] + 4}))["rc_tag"] == "H"


def test_band_loudness_equals_the_time_signal_route_for_broadband_noise():
    """ISO 532-1 from 1/3-octave levels vs mosqito's own filter bank on a noise signal with those levels."""
    pytest.importorskip("mosqito")
    from mosqito.sq_metrics import loudness_zwst
    levels = 60 - 3 * np.abs(np.log2(BANDS / 500))
    fs, n = 48000, 96000
    signal = broadband_noise(BANDS, metrics.mean_square_from_level(levels), fs, n, 12.0, np.random.default_rng(1))
    from_bands = metrics.loudness_sone(BANDS, levels, "free")
    from_signal = float(np.squeeze(loudness_zwst(signal, fs, field_type="free")[0]))
    assert from_bands == pytest.approx(from_signal, rel=0.05)
