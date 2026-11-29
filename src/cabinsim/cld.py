"""Constrained-layer damping (CLD) of the skin: Ross-Kerwin-Ungar (RKU) three-layer model.

Layers: 1 = base plate (skin), 2 = viscoelastic core (shear only), 3 = constraining foil.
[LIT] Ross, Kerwin & Ungar (1959), "Damping of plate flexural vibrations by means of viscoelastic
laminae"; Nashif, Jones & Henderson (1985), Vibration Damping, ch. 6; Mead (1998), Passive
Vibration Control, ch. 8.

With the core's own extensional stiffness neglected (E2 h2 << E1 h1, E3 h3), the composite
bending stiffness per unit width is

    B* = D1 (1 + j eta1) + D3 (1 + j eta3) + (D1 + D3) Y g* / (1 + g*)

    Y  = (E1' h1 E3' h3 / (E1' h1 + E3' h3)) H31^2 / (D1 + D3)        geometric parameter
    g* = G2 (1 + j beta) / (k^2 h2) * (1 / (E1' h1) + 1 / (E3' h3))  shear parameter
    H31 = h2 + (h1 + h3) / 2,  E' = E / (1 - nu^2) (plate modulus),  D = E' h^3 / 12

k is the flexural wavenumber of the treated plate, k^4 = w^2 m'' / Re(B*), solved by fixed-point
iteration. For eta1 = eta3 = 0 this reproduces Ungar's closed form

    eta = Y g beta / (1 + (2 + Y) g + (1 + Y)(1 + beta^2) g^2),   g = |g*| / sqrt(1 + beta^2)

which is checked in tests/test_cld.py and on the app's Validation page.

Partial coverage c (patches on a share c of the skin) is taken as a strain-energy average of
treated and untreated plate at the same wavenumber [ASM]:

    eta_eff = (c Im B* + (1 - c) eta1 D1) / (c Re B* + (1 - c) D1),   D_eff = c Re B* + (1 - c) D1
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .materials import DampingCurve


@dataclass(frozen=True)
class CldLayers:
    """Inputs of the RKU model, SI units. Base = skin, core = viscoelastic, foil = constraining layer."""
    base_modulus_pa: float
    base_poisson: float
    base_thickness_m: float
    base_density: float
    base_loss_factor: float
    core_shear_modulus_pa: float
    core_loss_factor: float
    core_thickness_m: float
    core_density: float
    foil_modulus_pa: float
    foil_poisson: float
    foil_thickness_m: float
    foil_density: float
    foil_loss_factor: float = 0.0
    coverage: float = 1.0
    core_reference_hz: float = 1000.0
    core_stiffening_exponent: float = 0.0     # G2(f) = G2_ref (f / f_ref)^n, 0 = frequency-independent

    @property
    def added_mass_full_kg_m2(self) -> float:
        return self.core_density * self.core_thickness_m + self.foil_density * self.foil_thickness_m

    @property
    def added_mass_kg_m2(self) -> float:
        """Mass smeared over the whole skin (coverage applied)."""
        return self.coverage * self.added_mass_full_kg_m2

    def _plate(self) -> tuple[float, float, float, float]:
        e1 = self.base_modulus_pa / (1 - self.base_poisson**2)
        e3 = self.foil_modulus_pa / (1 - self.foil_poisson**2)
        d1 = e1 * self.base_thickness_m**3 / 12
        d3 = e3 * self.foil_thickness_m**3 / 12
        return e1, e3, d1, d3

    @property
    def geometric_parameter(self) -> float:
        """Y of RKU."""
        e1, e3, d1, d3 = self._plate()
        h31 = self.core_thickness_m + (self.base_thickness_m + self.foil_thickness_m) / 2
        s1, s3 = e1 * self.base_thickness_m, e3 * self.foil_thickness_m
        return s1 * s3 / (s1 + s3) * h31**2 / (d1 + d3)

    def core_shear_modulus(self, frequency_hz) -> np.ndarray:
        f = np.asarray(frequency_hz, float)
        return self.core_shear_modulus_pa * (f / self.core_reference_hz) ** self.core_stiffening_exponent

    def shear_parameter(self, frequency_hz, wavenumber) -> np.ndarray:
        """Complex g* at the given flexural wavenumber."""
        e1, e3, _, _ = self._plate()
        compliance = 1 / (e1 * self.base_thickness_m) + 1 / (e3 * self.foil_thickness_m)
        g2 = self.core_shear_modulus(frequency_hz) * (1 + 1j * self.core_loss_factor)
        return g2 / (np.asarray(wavenumber) ** 2 * self.core_thickness_m) * compliance

    def treated_stiffness(self, frequency_hz, wavenumber) -> np.ndarray:
        """Complex B* of the fully treated plate."""
        _, _, d1, d3 = self._plate()
        g = self.shear_parameter(frequency_hz, wavenumber)
        y = self.geometric_parameter
        return (d1 * (1 + 1j * self.base_loss_factor) + d3 * (1 + 1j * self.foil_loss_factor)
                + (d1 + d3) * y * g / (1 + g))

    def solve(self, frequency_hz, iterations: int = 30) -> dict[str, np.ndarray]:
        """Effective stiffness and loss factor of the skin (coverage applied), plus the treated-area values."""
        f = np.atleast_1d(np.asarray(frequency_hz, float))
        omega = 2 * np.pi * f
        _, _, d1, _ = self._plate()
        m_treated = self.base_density * self.base_thickness_m + self.added_mass_full_kg_m2
        stiffness = np.full_like(f, d1)
        for _ in range(iterations):
            k = (omega**2 * m_treated / stiffness) ** 0.25
            b = self.treated_stiffness(f, k)
            stiffness = b.real
        c = self.coverage
        real = c * b.real + (1 - c) * d1
        imag = c * b.imag + (1 - c) * self.base_loss_factor * d1
        g = self.shear_parameter(f, k)
        return dict(frequency_hz=f, wavenumber=k, shear_parameter=np.abs(g) / np.sqrt(1 + self.core_loss_factor**2),
                    treated_loss_factor=b.imag / b.real, treated_stiffness_ratio=b.real / d1,
                    loss_factor=imag / real, stiffness_ratio=real / d1)

    def curve(self, frequency_hz) -> DampingCurve:
        s = self.solve(frequency_hz)
        return DampingCurve(tuple(float(x) for x in s["frequency_hz"]), tuple(float(x) for x in s["stiffness_ratio"]),
                            tuple(float(x) for x in s["loss_factor"]), float(self.base_loss_factor))


def ungar_loss_factor(y: float, g: np.ndarray | float, beta: float) -> np.ndarray:
    """Closed-form RKU loss factor of the treated plate (base and foil undamped)."""
    g = np.asarray(g, float)
    return y * g * beta / (1 + (2 + y) * g + (1 + y) * (1 + beta**2) * g**2)


def optimum_shear_parameter(y: float, beta: float) -> float:
    """g that maximises eta:  g_opt = 1 / sqrt((1 + Y)(1 + beta^2))."""
    return 1 / np.sqrt((1 + y) * (1 + beta**2))


def maximum_loss_factor(y: float, beta: float) -> float:
    """eta_max = Y beta / (2 + Y + 2 / g_opt)."""
    return y * beta / (2 + y + 2 / optimum_shear_parameter(y, beta))


DEFAULT_CURVE_HZ = np.geomspace(20.0, 12500.0, 64)


def cld_from_config(skin_cfg: dict, materials: dict) -> CldLayers | None:
    """Build the RKU inputs from a solution's skin block, or None when there is no `cld` block enabled."""
    cfg = skin_cfg.get("cld") or {}
    if not cfg.get("enabled", False):
        return None
    base = materials["solids"][skin_cfg["material"]]
    core = materials["viscoelastic"][cfg["viscoelastic"]]
    foil = materials["solids"][cfg["constraining_material"]]
    return CldLayers(
        base_modulus_pa=base["youngs_modulus"], base_poisson=base["poisson_ratio"], base_thickness_m=skin_cfg["thickness"],
        base_density=base["density"], base_loss_factor=base["loss_factor"],
        core_shear_modulus_pa=core["shear_modulus"], core_loss_factor=core["loss_factor"],
        core_thickness_m=cfg["viscoelastic_thickness"], core_density=core["density"],
        foil_modulus_pa=foil["youngs_modulus"], foil_poisson=foil["poisson_ratio"],
        foil_thickness_m=cfg["constraining_thickness"], foil_density=foil["density"], foil_loss_factor=foil["loss_factor"],
        coverage=cfg["coverage"], core_reference_hz=core.get("reference_frequency", 1000.0),
        core_stiffening_exponent=core.get("stiffening_exponent", 0.0))


def skin_added_mass(skin_cfg: dict, materials: dict) -> float:
    """Damping-treatment mass on the skin: from the RKU layers when `cld` is enabled, else `added_mass`."""
    layers = cld_from_config(skin_cfg, materials)
    return layers.added_mass_kg_m2 if layers is not None else skin_cfg.get("added_mass", 0.0)
