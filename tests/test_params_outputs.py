"""Configuration, exports, figures, sound files and the config writer."""
import json

import numpy as np
import pytest

from cabinsim import plots
from cabinsim.assumptions import select_records
from cabinsim.auralisation import band_levels_of_signal, synthesise
from cabinsim.config_writer import write_config
from cabinsim.demo_export import build_demo_data
from cabinsim.export import json_text, spectra_csv_text, summary_csv_text
from cabinsim.model import run
from cabinsim.params import VALID_SOURCES, load_params


def test_every_value_is_tagged(params):
    assert params.records and all(r.source in VALID_SOURCES for r in params.records)
    register = select_records(params.records, include_all=False)
    assert {r.source for r in register} <= {"ASM", "FIT"}
    assert any(r.source == "FIT" for r in register)


def test_variants_and_treatments(params):
    assert list(params.solutions) == ["V0_bare", "V1_passive", "V2_amm_mpp", "V3_active_trim"]
    for solution in params.solutions.values():
        assert all(key in params.materials["treatments"] for key in solution["treatments"])
    assert params.solutions["V3_active_trim"]["amm"] and params.solutions["V3_active_trim"]["active_control"]
    assert not params.solutions["V2_amm_mpp"]["active_control"]


def test_exports(results):
    data = json.loads(json_text(results))
    assert set(data["solutions"]) == set(results["solutions"])
    assert spectra_csv_text(results).splitlines()[0].startswith("band_hz,incident_db,V0_bare_tl_db")
    assert len(summary_csv_text(results).splitlines()) == 1 + 2 * len(results["solutions"])
    assert set(build_demo_data(results)["summary"]) == set(results["solutions"])


def test_all_figures(results):
    import matplotlib.pyplot as plt
    figures = plots.all_figures(json.loads(json_text(results)))        # also works on a JSON round trip
    assert len(figures) == 8
    for figure in figures.values():
        plt.close(figure)


def test_sound_files_keep_the_band_levels(params, results):
    cases = synthesise(results, params.audio)
    assert len(cases) == len(results["solutions"])
    bands = np.asarray(results["bands_hz"])
    for case in cases:
        realised = band_levels_of_signal(case.signal_pa, params.audio["sample_rate"], bands)
        assert realised[bands >= 50] == pytest.approx(np.asarray(case.spectrum_db)[bands >= 50], abs=0.6)


def test_config_writer_round_trip(params, results, tmp_path):
    edited = params.copy()
    write_config(edited, tmp_path)
    again = run(load_params(tmp_path))
    for name, solution in results["solutions"].items():
        assert again["solutions"][name]["seated"]["dba"] == pytest.approx(solution["seated"]["dba"])
    edited.materials["treatments"]["trim_with_septum"]["surface_mass"] = 3.0
    write_config(edited, tmp_path / "changed")
    text = (tmp_path / "changed" / "materials.yaml").read_text()
    assert "[changed in app]" in text
