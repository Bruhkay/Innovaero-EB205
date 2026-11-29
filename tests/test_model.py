"""The report model: with every correction off it must give the submitted report (Tables 5, 8, 9);
each correction must change the levels by exactly its stated amount."""
import numpy as np
import pytest

from cabinsim.model import CORRECTIONS, build_setup, run, skin_tl

REPORT_TABLE_9 = {          # seated dB(A), overall dB, SIL dB, NC rating
    "V0_bare": (67.7, 75.9, 54.0, None),
    "V1_passive": (54.9, 71.9, 41.9, 55),
    "V2_amm_mpp": (52.7, 70.7, 41.9, 50),
    "V3_active_trim": (51.5, 69.8, 41.7, 50),
}
REPORT_RECLINED_DBA = {"V1_passive": 56.9, "V3_active_trim": 53.5}


def test_as_submitted_reproduces_report_table_5(submitted):
    table = submitted["octave_table"]
    assert table["tl_db"] == pytest.approx([18.0, 22.5, 25.7, 29.2, 34.5, 35.6, 41.3, 55.6], abs=0.5)
    assert table["ear_db"] == pytest.approx([68.8, 67.3, 67.1, 69.6, 56.5, 50.4, 39.7, 20.4], abs=0.5)


@pytest.mark.parametrize("name", list(REPORT_TABLE_9))
def test_as_submitted_reproduces_report_table_9(submitted, name):
    dba, overall, sil, nc = REPORT_TABLE_9[name]
    seated = submitted["solutions"][name]["seated"]
    assert seated["dba"] == pytest.approx(dba, abs=0.2)
    assert seated["overall_db"] == pytest.approx(overall, abs=0.8)
    assert seated["sil_db"] == pytest.approx(sil, abs=0.5)
    if nc is not None:
        assert seated["nc"] == nc
    if name in REPORT_RECLINED_DBA:
        assert submitted["solutions"][name]["reclined"]["dba"] == pytest.approx(REPORT_RECLINED_DBA[name], abs=0.2)


def test_mass_budget_matches_report_table_8(results):
    expected = {"V0_bare": (0.0, 0.0, 0), "V1_passive": (2.74, 95.9, 47), "V2_amm_mpp": (3.74, 130.9, 64),
                "V3_active_trim": (4.04, 141.4, 69)}
    for name, (per_m2, kg, fuel) in expected.items():
        s = results["solutions"][name]
        assert s["added_kg_m2"] == pytest.approx(per_m2)
        assert s["added_kg"] == pytest.approx(kg, abs=0.05)
        assert s["fuel_kg"] == pytest.approx(fuel, abs=0.6)


def test_each_correction_has_its_stated_size(params, flight, results):
    impedance = 10 * np.log10(flight.cabin.impedance_rayl / flight.outside.impedance_rayl)
    projected = 10 * np.log10(results["geometry"]["cos_theta"])
    assert impedance == pytest.approx(4.86, abs=0.01) and projected == pytest.approx(-2.48, abs=0.01)
    assert results["source"]["receiver_offset_db"] == pytest.approx(impedance + projected)
    off = {name: False for name in CORRECTIONS}
    base = run(params, off)["solutions"]["V0_bare"]["seated"]["total_db"]
    for name, delta in (("cabin_impedance", impedance), ("projected_area", projected)):
        shifted = run(params, dict(off, **{name: True}))["solutions"]["V0_bare"]["seated"]["total_db"]
        assert np.asarray(shifted) - np.asarray(base) == pytest.approx(delta)


def test_skin_damping_mass_only_changes_the_treated_walls(params):
    off = {name: False for name in CORRECTIONS}
    without = run(params, off)["solutions"]
    with_mass = run(params, dict(off, skin_damping_mass=True))["solutions"]
    assert with_mass["V0_bare"]["tl_db"] == pytest.approx(without["V0_bare"]["tl_db"])
    assert with_mass["V1_passive"]["m1_kg_m2"] == pytest.approx(6.68)
    assert with_mass["V1_passive"]["seated"]["dba"] < without["V1_passive"]["seated"]["dba"]


def test_ledger_ends_at_the_corrected_result(results):
    last = results["corrections_ledger"][-1]
    assert all(last["corrections"].values())
    for name, solution in results["solutions"].items():
        assert last["seated_dba"][name] == pytest.approx(solution["seated"]["dba"])
    first = results["corrections_ledger"][0]
    assert first["step"] == "as submitted"
    assert first["seated_dba"]["V0_bare"] == pytest.approx(results["as_submitted"]["V0_bare"]["seated"]["dba"])


def test_reclined_is_seated_plus_the_offset(params, results):
    for solution in results["solutions"].values():
        diff = np.asarray(solution["reclined"]["total_db"]) - np.asarray(solution["seated"]["total_db"])
        assert diff == pytest.approx(params.model["reclined_offset"])


def test_active_control_acts_only_in_its_band(params, results):
    bands = np.asarray(results["bands_hz"])
    v2 = np.asarray(results["solutions"]["V2_amm_mpp"]["seated"]["total_db"])
    v3 = np.asarray(results["solutions"]["V3_active_trim"]["seated"]["total_db"])
    low, high = params.model["anc_band"]
    inside = (bands >= low) & (bands <= high)
    assert v2[inside] - v3[inside] == pytest.approx(params.model["anc_gain"])
    assert v2[~inside] == pytest.approx(v3[~inside])
    assert results["solutions"]["V3_active_trim"]["seated"]["sil_db"] == pytest.approx(
        results["solutions"]["V2_amm_mpp"]["seated"]["sil_db"])            # SIL starts at 500 Hz


def test_treated_wall_is_capped_but_never_below_the_skin(params, results):
    setup = build_setup(params)
    cap = params.model["flanking_cap"]
    for name in ("V1_passive", "V2_amm_mpp", "V3_active_trim"):
        solution = results["solutions"][name]
        tl = np.asarray(solution["tl_db"])
        skin = skin_tl(setup, solution["m1_kg_m2"])
        assert np.all(tl >= skin - 1e-9)
        assert np.all((tl <= cap + 1e-9) | np.isclose(tl, skin))


def test_report_table_9_inconsistencies_are_corrected_by_computation(submitted):
    """Table 9 lists V1 reclined as NC-55 and V0 as RC 59(N); computed from the spectra they are NC-60 and 59(R)."""
    assert submitted["solutions"]["V1_passive"]["reclined"]["nc"] == 60
    v0 = submitted["solutions"]["V0_bare"]["seated"]
    assert (v0["rc"], v0["rc_tag"]) == (59, "R")
