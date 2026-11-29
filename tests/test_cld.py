"""Constrained-layer damping (RKU) checks against closed forms."""
import numpy as np
import pytest

from cabinsim.cld import (CldLayers, cld_from_config, maximum_loss_factor, optimum_shear_parameter,
                          ungar_loss_factor)
from cabinsim.params import load_params


def layers(**changes):
    base = dict(base_modulus_pa=60e9, base_poisson=0.3, base_thickness_m=0.004, base_density=1570, base_loss_factor=0.0,
                core_shear_modulus_pa=2e6, core_loss_factor=1.0, core_thickness_m=0.0009, core_density=1000,
                foil_modulus_pa=73.1e9, foil_poisson=0.33, foil_thickness_m=0.00025, foil_density=2780)
    base.update(changes)
    return CldLayers(**base)


def test_matches_ungar_closed_form():
    c = layers()
    s = c.solve(np.geomspace(50, 8000, 20))
    expected = ungar_loss_factor(c.geometric_parameter, s["shear_parameter"], c.core_loss_factor)
    assert np.allclose(s["treated_loss_factor"], expected, rtol=1e-9)


def test_optimum_and_maximum():
    y, beta = 0.5, 1.0
    g = np.geomspace(1e-3, 1e3, 20001)
    eta = ungar_loss_factor(y, g, beta)
    assert g[np.argmax(eta)] == pytest.approx(optimum_shear_parameter(y, beta), rel=1e-3)
    assert eta.max() == pytest.approx(maximum_loss_factor(y, beta), rel=1e-6)


def test_rigid_core_gives_composite_stiffness():
    """g -> infinity: parallel-axis stiffness of skin + foil about the common neutral axis."""
    c = layers(core_shear_modulus_pa=1e15)
    e1 = 60e9 / (1 - 0.3**2); e3 = 73.1e9 / (1 - 0.33**2)
    h1, h2, h3 = 0.004, 0.0009, 0.00025
    s1, s3 = e1 * h1, e3 * h3
    d = s3 * (h2 + (h1 + h3) / 2) / (s1 + s3)                    # neutral-axis shift from the skin mid-plane
    composite = e1 * h1**3 / 12 + e3 * h3**3 / 12 + s1 * d**2 + s3 * (h2 + (h1 + h3) / 2 - d) ** 2
    s = c.solve([500.0])
    assert s["treated_stiffness_ratio"][0] == pytest.approx(composite / (e1 * h1**3 / 12), rel=1e-6)
    assert s["treated_loss_factor"][0] == pytest.approx(0.0, abs=1e-6)


def test_coverage_limits_and_wavenumber():
    f = np.array([100.0, 1000.0])
    assert np.allclose(layers(coverage=0.0, base_loss_factor=0.01).solve(f)["loss_factor"], 0.01)
    c = layers()
    s = c.solve(f)
    m = 1570 * 0.004 + c.added_mass_full_kg_m2
    d1 = 60e9 / (1 - 0.3**2) * 0.004**3 / 12
    assert np.allclose(s["wavenumber"] ** 4, (2 * np.pi * f) ** 2 * m / (s["treated_stiffness_ratio"] * d1), rtol=1e-6)


def test_report_cld_mass_and_damping():
    p = load_params()
    c = cld_from_config(p.solutions["V1_passive"]["skin"], p.materials)
    assert c.added_mass_kg_m2 == pytest.approx(0.40, abs=0.01)           # report Table 8
    eta = c.solve([125, 500, 2000])["loss_factor"]
    assert np.all((eta > 0.01) & (eta < 0.05))
