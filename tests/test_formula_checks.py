"""Every formula check shown on the app's Validation page must pass."""
from cabinsim.formula_checks import run_checks


def test_all_formula_checks_pass(params):
    rows = run_checks(params)
    failed = [f"{r['check']}: model {r['model']:.5g} vs {r['reference']:.5g}" for r in rows if not r["passed"]]
    assert len(rows) >= 20
    assert not failed, failed
