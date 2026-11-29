import pytest

from cabinsim.atmosphere import flight_condition
from cabinsim.model import CORRECTIONS, run
from cabinsim.params import load_params


@pytest.fixture(scope="session")
def params():
    return load_params()


@pytest.fixture(scope="session")
def flight(params):
    return flight_condition(params.flight)


@pytest.fixture(scope="session")
def results(params):
    """Default run: every correction on (model.yaml)."""
    return run(params)


@pytest.fixture(scope="session")
def submitted(params):
    """The report as submitted: every correction off."""
    return run(params, {name: False for name in CORRECTIONS})
