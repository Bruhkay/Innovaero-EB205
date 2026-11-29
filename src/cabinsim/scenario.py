"""Run scenarios: the full cabinsim model, or the technical report's simplified assumptions.

`report` reproduces the report's set-up (InnovAero 2026 technical report, Table 2) inside cabinsim,
so code and report can be compared like for like:
  * engine noise only, no turbulent boundary layer   (the report has no TBL path)
  * one engine (the near one)                          (AS-4: dominant path only)
  * anechoic cabin, direct field only                  (AS-3: no reflections)
  * ear 1.0 m from the wall, 1.2 m above the floor     (AS-9)
Everything else (sidewall physics, bridge path, materials, variants) stays the same.
"""
from __future__ import annotations

from .params import Params

SCENARIOS = ("full", "report")


def apply_scenario(params: Params, name: str = "report") -> Params:
    """Return a copy of `params` set up for scenario `name`."""
    if name not in SCENARIOS:
        raise ValueError(f"unknown scenario {name!r}; choose from {SCENARIOS}")
    result = params.copy()
    if name == "report":
        result.tbl["enabled"] = False
        result.engine["mirror_left_engine"] = False
        result.cabin["reverberant_field"] = False
        result.cabin["head_distance_from_trim"] = 1.0
        result.cabin["head_height_above_floor"] = 1.2
    return result
