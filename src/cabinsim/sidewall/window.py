"""Cabin windows: a parallel transmission path through the sidewall.

The window is a stack of acrylic panes with air between them and no blanket. It is solved with the
same TMM as the wall (flat panes, no pressurisation tension, radiation windowed to the pane size).
Each sidewall panel of the cabin model gets the share of its area that is glazing:

    tau_panel = (1 - phi) tau_wall + phi tau_window

phi comes from the window belt (centre height, height) and one window of width w per pitch p:
phi = (arc overlap of panel and belt / panel arc) * w / p * clear_area_factor.

Limitations [ASM]: the panes are treated as infinite plates. Below the first pane mode
(about 150 Hz for a 0.27 x 0.47 m, 9.5 mm acrylic pane) a real pane is stiffness controlled and
transmits less, so the window path is conservative there. No bridge path through the window frame.
"""
from __future__ import annotations

import numpy as np

from ..geometry import PanelGrid
from ..materials import solid_plate
from .stack import Sidewall
from .tmm import AirLayer, Layer, PlateLayer


def window_enabled(fuselage: dict) -> bool:
    return bool((fuselage.get("window") or {}).get("enabled", False))


def build_window(window_cfg: dict, materials: dict, with_inner_pane: bool = True) -> Sidewall:
    """Outer pane | air | middle pane | reveal air | inner pane (the inner pane only when there is a trim)."""
    solid = materials["solids"][window_cfg["pane_material"]]
    outer = solid_plate(solid, window_cfg["outer_pane_thickness"])
    middle = solid_plate(solid, window_cfg["middle_pane_thickness"])
    layers: list[Layer] = [PlateLayer(outer, "outer pane"), AirLayer(window_cfg["pane_gap"], "pane gap"),
                           PlateLayer(middle, "middle pane")]
    inner = None
    if with_inner_pane:
        inner = solid_plate(solid, window_cfg["inner_pane_thickness"])
        layers += [AirLayer(window_cfg["reveal_depth"], "reveal"), PlateLayer(inner, "inner pane")]
    return Sidewall(name="window", layers=layers, skin=outer, trim=inner, added_piezo_mass_kg_m2=0.0)


def window_area_fraction(panels: PanelGrid, window_cfg: dict, floor_z_m: float, panel_angle_rad: float) -> np.ndarray:
    """Glazing share phi of each panel, shape (n_x, n_phi)."""
    radius = panels.radius_m
    elevation = np.arcsin(np.clip(np.sin(panels.phi_rad), -1, 1))            # same for both sides
    z_centre = floor_z_m + window_cfg["centre_above_floor"]
    belt_centre = np.arcsin(np.clip(z_centre / radius, -1, 1))
    half_belt = window_cfg["height"] / (2 * radius)
    low = np.maximum(elevation - panel_angle_rad / 2, belt_centre - half_belt)
    high = np.minimum(elevation + panel_angle_rad / 2, belt_centre + half_belt)
    vertical_share = np.clip(high - low, 0.0, None) / panel_angle_rad
    axial_share = window_cfg["width"] / window_cfg["pitch"]
    return vertical_share * axial_share * window_cfg["clear_area_factor"]
