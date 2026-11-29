"""Turn one solution from solutions.yaml into a list of TMM layers."""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from ..atmosphere import FlightCondition
from ..cld import DEFAULT_CURVE_HZ, cld_from_config
from ..materials import Plate, given_plate, pressurised_cylinder, solid_plate
from .closed_form import mass_air_mass_frequency
from .tmm import AirLayer, Layer, PlateLayer, PorousLayer, ResonatorLayer


@dataclass(frozen=True)
class Sidewall:
    """Sidewall of one solution: TMM layers plus the two plates other models need.

    `trim` is None for a bare shell (skin only). `mass_air_mass_hz` is the double-wall resonance of
    this build-up (skin vs everything on the cabin side, cabin-pressure air, gamma = 1.4), None for a bare shell.
    """
    name: str
    layers: list[Layer]
    skin: Plate
    trim: Plate | None
    added_piezo_mass_kg_m2: float
    mass_air_mass_hz: float | None = None
    limit_frequency_hz: float | None = None

    @property
    def bare(self) -> bool:
        return self.trim is None

    @property
    def surface_mass_kg_m2(self) -> float:
        """Total m'' of the build-up (plates + blanket + resonator layers)."""
        total = 0.0
        for layer in self.layers:
            if isinstance(layer, PlateLayer):
                total += layer.plate.surface_mass_kg_m2
            elif isinstance(layer, PorousLayer):
                total += layer.bulk_density_kg_m3 * layer.thickness_m
            elif isinstance(layer, ResonatorLayer):
                total += layer.surface_mass_kg_m2
        return total

    @property
    def inner_leaf_mass_kg_m2(self) -> float:
        """Everything that moves with the trim (septum, AMM, trim panel): m2 of the double wall."""
        if self.bare:
            return 0.0
        total, past_skin = 0.0, False
        for layer in self.layers:
            if isinstance(layer, PlateLayer) and layer.name == "skin":
                past_skin = True
                continue
            if past_skin and isinstance(layer, PlateLayer):
                total += layer.plate.surface_mass_kg_m2
            elif past_skin and isinstance(layer, ResonatorLayer):
                total += layer.surface_mass_kg_m2
        return total


def build_sidewall(name: str, solution: dict, materials: dict, fuselage: dict,
                   flight: FlightCondition, piezo_mass_kg_m2: float = 0.0) -> Sidewall:
    """Skin (+damping, +piezo mass, curved, pressurised) | blanket | (septum) | air | (AMM) | trim.

    `piezo_mass_kg_m2` is the PZT patch mass smeared over the bay; only used when the
    solution has piezo_shunt: true. Its electrical effect is handled by the bay model.
    A solution with `bare_shell: true` is the skin alone.
    """
    skin_cfg = solution["skin"]
    skin = solid_plate(materials["solids"][skin_cfg["material"]], skin_cfg["thickness"])
    piezo_mass = piezo_mass_kg_m2 if solution.get("piezo_shunt", False) else 0.0
    cld = cld_from_config(skin_cfg, materials)
    if cld is None:      # damping given as a lumped mass and loss factor
        skin = skin.with_changes(surface_mass_kg_m2=skin.surface_mass_kg_m2 + skin_cfg["added_mass"] + piezo_mass,
                                 loss_factor=skin.loss_factor + skin_cfg["added_loss_factor"])
    else:                # RKU constrained-layer model: mass from the layers, D(f) and eta(f) from the curve
        curve = cld.curve(DEFAULT_CURVE_HZ)
        band = (np.asarray(curve.frequency_hz) >= 100) & (np.asarray(curve.frequency_hz) <= 2000)
        skin = skin.with_changes(surface_mass_kg_m2=skin.surface_mass_kg_m2 + cld.added_mass_kg_m2 + piezo_mass,
                                 loss_factor=float(np.mean(np.asarray(curve.loss_factor)[band])), damping_curve=curve)
    skin = pressurised_cylinder(skin, fuselage["radius"], flight.pressure_difference_pa,
                                fuselage["pressurised_skin_tension"])
    if solution.get("bare_shell", False):
        return Sidewall(name=name, layers=[PlateLayer(skin, "skin")], skin=skin, trim=None,
                        added_piezo_mass_kg_m2=piezo_mass)

    blanket_cfg = solution["blanket"]
    porous = materials["porous"][blanket_cfg["material"]]
    depth = fuselage["sidewall_depth"]
    air_gap = depth - blanket_cfg["thickness"]
    if air_gap < 0:
        raise ValueError(f"{name}: blanket ({blanket_cfg['thickness']} m) is thicker than the sidewall depth")

    trim_cfg = solution["trim"]
    trim = given_plate(materials["panels"][trim_cfg["panel"]])
    trim = trim.with_changes(surface_mass_kg_m2=trim.surface_mass_kg_m2 + trim_cfg["added_mass"])

    layers: list[Layer] = [PlateLayer(skin, "skin")]
    if blanket_cfg["thickness"] > 0:
        layers.append(PorousLayer(blanket_cfg["thickness"], porous["flow_resistivity"], porous["density"]))
    septum_mass = 0.0
    if solution["septum"]["enabled"]:
        septum = given_plate(materials["panels"]["limp_septum"])
        septum = septum.with_changes(surface_mass_kg_m2=solution["septum"]["surface_mass"])
        septum_mass = septum.surface_mass_kg_m2
        layers.append(PlateLayer(septum, "septum"))
    if air_gap > 0:
        layers.append(AirLayer(air_gap))

    amm_cfg = solution.get("amm", {}) or {}
    amm_mass = amm_cfg.get("surface_mass", 0.0) if amm_cfg.get("enabled", False) else 0.0
    inner_mass = trim.surface_mass_kg_m2 + septum_mass + amm_mass
    f0 = mass_air_mass_frequency(skin.surface_mass_kg_m2, inner_mass, depth, flight.cabin.pressure_pa)
    if amm_mass > 0:
        tuning = amm_cfg.get("tuning_frequency", "auto")
        f_tuned = f0 if tuning in (None, "auto") else float(tuning)
        resonant = amm_mass * amm_cfg["resonant_fraction"]
        layers.append(ResonatorLayer(amm_mass - resonant, resonant, f_tuned, amm_cfg["loss_factor"]))
    layers.append(PlateLayer(trim, "trim"))
    limit = flight.cabin.sound_speed_m_s / (2 * 3.141592653589793 * depth)
    return Sidewall(name=name, layers=layers, skin=skin, trim=trim, added_piezo_mass_kg_m2=piezo_mass,
                    mass_air_mass_hz=f0, limit_frequency_hz=limit)
