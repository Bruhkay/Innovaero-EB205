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
    kinds = {name: {params.materials["treatments"][k]["type"] for k in s["treatments"]} for name, s in params.solutions.items()}
    assert {"metamaterial", "active"} <= kinds["V3_active_trim"] and "active" not in kinds["V2_amm_mpp"]


def test_layer_flags_follow_the_layers(results):
    """The metamaterial and active control act because their layers are in the variant, not by a flag."""
    flags = {name: (s["amm"], s["active_control"]) for name, s in results["solutions"].items()}
    assert flags == {"V0_bare": (False, False), "V1_passive": (False, False), "V2_amm_mpp": (True, False),
                     "V3_active_trim": (True, True)}


def test_exports(results):
    data = json.loads(json_text(results))
    assert set(data["solutions"]) == set(results["solutions"])
    assert spectra_csv_text(results).splitlines()[0].startswith("band_hz,incident_db,V0_bare_tl_db")
    assert len(summary_csv_text(results).splitlines()) == 1 + len(results["solutions"])
    assert set(build_demo_data(results)["summary"]) == set(results["solutions"])


def test_all_figures(results):
    import matplotlib.pyplot as plt
    figures = plots.all_figures(json.loads(json_text(results)))        # also works on a JSON round trip
    assert len(figures) == 7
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


def test_new_materials_are_used_and_written_back(params, tmp_path):
    """Materials added in the app: every property of their type enters the result, and the config round-trips."""
    edited = params.copy()
    treatments = edited.materials["treatments"]
    treatments["foam"] = dict(label="Melamine foam", type="absorber", density=9.0, thickness=0.06, flow_resistivity=10000.0)
    treatments["mam_2"] = dict(label="Second MAM layer", type="metamaterial", cell_length_x=0.137, cell_length_y=0.117,
                               membrane_mass=0.092, prestress=200.0, loss_factor=0.001, added_mass=0.0052,
                               mass_diameter=0.04, frame_mass=0.1, distance_from_trim=0.017)
    edited.solutions["V2_amm_mpp"]["treatments"] = ["cld", "foam", "trim_with_septum", "amm_mpp", "mam_2"]
    first = run(edited)["solutions"]["V2_amm_mpp"]
    second_mass = 0.092 + 0.0052 / (0.137 * 0.117) + 0.1
    assert first["added_kg_m2"] == pytest.approx(0.40 + 9.0 * 0.06 + 2.0 + 1.0 + second_mass, abs=0.005)
    assert len(first["amm_peak_hz"]) == 2
    treatments["mam_2"]["prestress"] = 300.0                       # every listed property changes the result
    assert run(edited)["solutions"]["V2_amm_mpp"]["seated"]["dba"] != pytest.approx(first["seated"]["dba"], abs=1e-4)
    treatments["mam_2"]["prestress"] = 200.0
    write_config(edited, tmp_path)
    again = run(load_params(tmp_path))["solutions"]["V2_amm_mpp"]
    assert again["seated"]["dba"] == pytest.approx(first["seated"]["dba"])


def test_a_layer_without_its_properties_is_rejected(params):
    edited = params.copy()
    edited.materials["treatments"]["half"] = dict(label="incomplete", type="metamaterial", cell_length_x=0.1)
    edited.solutions["V2_amm_mpp"]["treatments"] = ["cld", "blanket", "trim_with_septum", "half"]
    with pytest.raises(ValueError, match="missing"):
        run(edited)
