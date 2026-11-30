"""The report's calculation chain from the engine to the passenger's ear, for every variant (task A2-A5).

  1. air at cruise and in the cabin          atmosphere.flight_condition     report Table 1
  2. geometry and the dominant path          geometry.decomposition          report 3.1, Table 4
  3. engine sound power and spectrum         source.engine_spectrum          report 3.2
  4. incident level on the outer shell       source.free_field_level_db      report 3.3
  5. transmission loss of each variant       wall_tl()                       report 3.4, 3.5, 6.1, AS-8, AS-10
  6. level at the seated passenger's ear     ear_levels()                    report 3.5, AS-9, AS-10
  7. ratings                                 rate()                          report 2, Table 9
  8. reclined (lying) passenger              reclined_case(), receiver.py    task A5, report 6.4

The corrections to the report (model.yaml -> corrections, docs/CORRECTIONS.md) can be switched one by
one; with all of them off the model gives the submitted report's numbers.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from . import amm, metrics, receiver, wall
from .atmosphere import FlightCondition, flight_condition
from .geometry import decomposition
from .params import Params
from .source import EngineSpectrum, engine_spectrum, free_field_level_db

CORRECTIONS = ("cabin_impedance", "projected_area", "skin_damping_mass", "amm_resonator")
PATHS = ("broadband", "tonal")


@dataclass(frozen=True)
class Setup:
    """Everything that does not depend on the variant."""
    params: Params
    corrections: dict
    flight: FlightCondition
    bands_hz: np.ndarray            # nominal centres (labels, ratings)
    frequencies_hz: np.ndarray      # exact centres (physics)
    geometry: dict
    spectrum: EngineSpectrum
    incident_db: dict               # {'broadband': ..., 'tonal': ...} band levels on the outer shell


def build_setup(params: Params, corrections: dict | None = None) -> Setup:
    flight = flight_condition(params.flight)
    chosen = dict(params.model["corrections"])
    chosen.update(corrections or {})
    bands = np.asarray(params.compartment["bands"], float)
    frequencies = metrics.exact_band_centres(bands)
    geometry = decomposition(params.compartment["size"], params.engine["position"],
                             params.compartment["outer_shell_face"])
    spectrum = engine_spectrum(frequencies, params.engine, flight.flight_speed_m_s)
    incident = {path: free_field_level_db(metrics.power_level_db(np.maximum(power, 1e-30)), geometry["distance_m"],
                                          flight.outside.impedance_rayl)
                for path, power in (("broadband", spectrum.broadband_w), ("tonal", spectrum.tonal_w))}
    return Setup(params=params, corrections=chosen, flight=flight, bands_hz=bands, frequencies_hz=frequencies,
                 geometry=geometry, spectrum=spectrum, incident_db=incident)


def total_db(paths_db: dict) -> np.ndarray:
    return metrics.db_sum(np.stack([paths_db[p] for p in PATHS]), axis=0)


# ------------------------------------------------------------------ skin
def skin_properties(params: Params, surface_mass_kg_m2: float, sound_speed_m_s: float) -> dict:
    """Ring frequency, quasi-isotropic bending stiffness and the orthotropic critical band of the skin.

    The critical band uses the two principal moduli and, as in the report, the cabin sound speed. For waves
    from outside the lowest trace-matching frequency uses the outside sound speed instead, and for the actual
    incidence it is f_c / sin^2(theta); the report's band lies between the two (docs/CORRECTIONS.md, note N1).
    """
    skin = params.materials["skin"]
    t, nu = skin["thickness"], skin["poisson_ratio"]
    c_l = wall.longitudinal_wave_speed(skin["youngs_modulus"], skin["density"], nu)
    band = sorted(wall.coincidence_frequency(sound_speed_m_s, surface_mass_kg_m2, wall.bending_stiffness(e, t, nu))
                  for e in skin["youngs_modulus_range"])
    return dict(longitudinal_wave_speed_m_s=c_l,
                ring_frequency_hz=wall.ring_frequency(c_l, params.materials["fuselage"]["radius"]),
                bending_stiffness_nm=wall.bending_stiffness(skin["youngs_modulus"], t, nu),
                critical_band_hz=band)


def skin_tl(setup: Setup, surface_mass_kg_m2: float) -> np.ndarray:
    """Curved, orthotropic CFRP skin between the outside air and the cabin-pressure air   [report 3.4, 3.5]

    TL = TL0(two media) - 5 dB (field incidence), with the coincidence plateau and the curvature correction.
    """
    model = setup.params.model
    z_out, z_in = setup.flight.outside.impedance_rayl, setup.flight.cabin.impedance_rayl
    props = skin_properties(setup.params, surface_mass_kg_m2, setup.flight.cabin.sound_speed_m_s)

    def field_tl(f):
        return wall.two_medium_mass_law_db(f, surface_mass_kg_m2, z_out, z_in) - model["field_incidence_correction"]

    tl = wall.coincidence_shape_db(setup.frequencies_hz, field_tl, props["critical_band_hz"],
                                   model["coincidence_dip"], model["coincidence_slope_above"])
    return tl + wall.curvature_correction_db(setup.frequencies_hz, props["ring_frequency_hz"],
                                             model["curvature_stiffening"], model["ring_frequency_dip"])


# ------------------------------------------------------------------ variants
# Layer types and the properties of each that the model uses (materials.yaml -> treatments).
LAYER_FIELDS = {
    "skin_layer": ("surface_mass",),                    # bonded to the skin: outer leaf m1
    "absorber": ("density", "thickness", "flow_resistivity"),   # blanket in the cavity
    "trim": ("surface_mass",),                          # inner leaf m2
    "metamaterial": ("surface_mass", "resonating_share", "tuning_frequency", "loss_factor"),
    "active": ("surface_mass", "reduction", "band"),
}


def layer_mass(item: dict) -> float:
    """Surface mass of a layer [kg/m^2]; an absorber's is its density times its thickness."""
    if item["type"] == "absorber":
        return float(item["density"]) * float(item["thickness"])
    return float(item["surface_mass"])


def build_up(setup: Setup, solution: dict) -> dict:
    """The layers of a variant sorted by type: leaf masses, the blanket, metamaterial cells, active control."""
    skin = setup.params.materials["skin"]
    treatments = setup.params.materials["treatments"]
    skin_layers = trim = added = 0.0
    absorbers, cells, actives = [], [], []
    for key in solution["treatments"]:
        item = treatments[key]
        kind = item.get("type")
        if kind not in LAYER_FIELDS:
            raise ValueError(f"treatment {key}: type must be one of {tuple(LAYER_FIELDS)}, got {kind!r}")
        missing = [f for f in LAYER_FIELDS[kind] if item.get(f) is None]
        if missing:
            raise ValueError(f"treatment {key} ({kind}): missing {', '.join(missing)}")
        mass = layer_mass(item)
        added += mass
        if kind == "skin_layer":
            skin_layers += mass
        elif kind == "trim":
            trim += mass
        elif kind == "absorber":
            absorbers.append((float(item["thickness"]), float(item["flow_resistivity"])))
        elif kind == "metamaterial":
            cells.append(dict(mass=mass, share=float(item["resonating_share"]), tuning=item["tuning_frequency"],
                              loss_factor=float(item["loss_factor"])))
        else:
            actives.append((float(item["reduction"]), tuple(float(f) for f in item["band"])))
    thickness = sum(t for t, _ in absorbers)
    flow = sum(t * r for t, r in absorbers) / thickness if thickness > 0 else None   # thickness-weighted
    m_skin = skin["density"] * skin["thickness"]
    m1 = m_skin + (skin_layers if setup.corrections["skin_damping_mass"] else 0.0)
    return dict(skin_kg_m2=m_skin, m1_kg_m2=m1, m2_kg_m2=trim, added_kg_m2=added, blanket_m=thickness,
                flow_resistivity=flow, cells=cells, actives=actives)


def wall_tl(setup: Setup, solution: dict) -> dict:
    """Transmission loss of one variant   [report 3.4, 6.1, AS-8, AS-10]

    No inner leaf (V0): the skin alone.
    Double wall: Sharp (1978) with m1 (skin side) and m2 (trim side); + metamaterial gain (C4: computed,
    amm.py; off: the report's flat AS-10 gain); capped at the flanking limit (AS-8), but never below the skin
    alone (the flanking path still crosses the skin, as in report Figure 3 above 4 kHz).
    """
    model = setup.params.model
    cabin = setup.flight.cabin
    layers = build_up(setup, solution)
    m1, m2 = layers["m1_kg_m2"], layers["m2_kg_m2"]
    tl_skin = skin_tl(setup, m1)
    result = dict(layers, mass_air_mass_hz=None, limit_frequency_hz=None, amm_gain_db=None, amm_tuning_hz=None)
    if m2 <= 0:
        return dict(result, tl_db=tl_skin)
    depth = setup.params.materials["cavity_depth"]
    f0 = wall.mass_air_mass_frequency(m1, m2, depth, cabin.pressure_pa)
    fl = wall.cavity_limit_frequency(cabin.sound_speed_m_s, depth)
    tl_inner = (wall.two_medium_mass_law_db(setup.frequencies_hz, m2, cabin.impedance_rayl, cabin.impedance_rayl)
                - model["field_incidence_correction"])
    tl = wall.sharp_double_wall_db(setup.frequencies_hz, tl_skin, tl_inner, skin_tl(setup, m1 + m2), f0, fl,
                                   depth, cabin.sound_speed_m_s)
    gain, tuning = amm_gain(setup, layers, depth, fl)
    tl = tl + gain
    tl = np.maximum(np.minimum(tl, model["flanking_cap"]), tl_skin)
    return dict(result, tl_db=tl, mass_air_mass_hz=f0, limit_frequency_hz=fl,
                amm_gain_db=gain.tolist() if np.any(gain) else None, amm_tuning_hz=tuning)


def amm_gain(setup: Setup, layers: dict, depth: float, limit_hz: float) -> tuple[np.ndarray, list | None]:
    """TL gain of the metamaterial layers   [correction amm_resonator: amm.py; off: report AS-10, flat]"""
    model = setup.params.model
    zero = np.zeros(len(setup.bands_hz))
    if not layers["cells"]:
        return zero, None
    if not setup.corrections["amm_resonator"]:
        return wall.band_gain_db(setup.bands_hz, model["amm_gain"], model["amm_band"]), None
    m1, m2, cabin = layers["m1_kg_m2"], layers["m2_kg_m2"], setup.flight.cabin
    total = sum(c["mass"] for c in layers["cells"])
    auto = wall.mass_air_mass_frequency(m1, m2 + total, depth, cabin.pressure_pa)
    families = [(c["mass"], c["share"], auto if c["tuning"] in (None, "auto") else float(c["tuning"]), c["loss_factor"])
                for c in layers["cells"]]
    gain = amm.amm_gain_db(setup.frequencies_hz, m1, m2, families, depth, cabin.density_kg_m3,
                           cabin.sound_speed_m_s, float(model["field_incidence_limit"]), limit_hz,
                           blanket_m=layers["blanket_m"], flow_resistivity=layers["flow_resistivity"])
    return gain, [f[2] for f in families]


def receiver_offset_db(setup: Setup) -> float:
    """Level change from the incident pressure to the ear, apart from the TL   [report 3.5 + corrections]

    report:     Lp,in = Lp,ext - TL
    corrected:  Lp,in = Lp,ext + 10 log10(cos theta) - TL + 10 log10(Z_cabin / Z_outside)
    The geometric term 10 log10(S / 2 pi r^2) (+0.4 dB at 1 m) stays neglected, as in the report.
    """
    offset = 0.0
    if setup.corrections["projected_area"]:
        offset += 10 * np.log10(setup.geometry["cos_theta"])
    if setup.corrections["cabin_impedance"]:
        offset += 10 * np.log10(setup.flight.cabin.impedance_rayl / setup.flight.outside.impedance_rayl)
    return float(offset)


def ear_levels(setup: Setup, tl_db: np.ndarray, actives: list) -> dict:
    """Band levels per path at the seated passenger's ear   [report 3.5, AS-9, AS-10]

    `actives` = (reduction dB, band Hz) of each active layer, taken off the level at the ear in its band.
    The reclined (lying) passenger is computed separately in reclined_case().
    """
    reduction = np.zeros(len(setup.bands_hz))
    for gain, band in actives:
        reduction = reduction + wall.band_gain_db(setup.bands_hz, gain, band)
    return {path: setup.incident_db[path] + receiver_offset_db(setup) - tl_db - reduction for path in PATHS}


def rate(setup: Setup, paths_db: dict) -> dict:
    """Band levels and every single-number rating of report Table 9."""
    bands = setup.bands_hz
    levels = total_db(paths_db)
    return dict(total_db=levels.tolist(), paths_db={k: np.asarray(v).tolist() for k, v in paths_db.items()},
                octaves_db={str(k): v for k, v in metrics.octave_levels(bands, levels).items()},
                overall_db=metrics.overall_level(levels), dba=metrics.a_weighted_level(bands, levels),
                sil_db=metrics.speech_interference_level(bands, levels),
                loudness_sone=metrics.loudness_sone(bands, levels, setup.params.compartment["loudness_field"]),
                **metrics.noise_criterion(bands, levels), **metrics.room_criterion(bands, levels))


def mass_budget(setup: Setup, added_kg_m2: float) -> dict:
    """Added mass over the whole envelope (materials enclose the compartment, task notes) and fuel   [report 5.3]"""
    model = setup.params.model
    kg = added_kg_m2 * setup.geometry["envelope_area_m2"]
    return dict(added_kg_m2=added_kg_m2, added_kg=kg, fuel_kg=kg * model["fuel_burn_rate"] * model["sector_time"])


def evaluate(setup: Setup) -> dict:
    """Every variant: TL, levels at the seated ear, ratings and mass."""
    solutions = {}
    for name, solution in setup.params.solutions.items():
        wall_result = wall_tl(setup, solution)
        ears = ear_levels(setup, wall_result["tl_db"], wall_result["actives"])
        masses = mass_budget(setup, wall_result["added_kg_m2"])
        solutions[name] = dict(
            label=solution["label"], description=solution["description"], treatments=list(solution["treatments"]),
            amm=bool(wall_result["cells"]), active_control=bool(wall_result["actives"]),
            tl_db=np.asarray(wall_result["tl_db"]).tolist(),
            m1_kg_m2=wall_result["m1_kg_m2"], m2_kg_m2=wall_result["m2_kg_m2"],
            mass_air_mass_hz=wall_result["mass_air_mass_hz"], limit_frequency_hz=wall_result["limit_frequency_hz"],
            amm_gain_db=wall_result["amm_gain_db"], amm_tuning_hz=wall_result["amm_tuning_hz"],
            seated=rate(setup, ears), **masses)
    return solutions


def reclined_case(setup: Setup, solutions: dict) -> dict:
    """Task A5: the passenger lying down   [task A5, report 6.4; replaces the report's flat +2 dB of AS-9]

    The level change from the seated to the lying ear is computed for the finite window wall in every band
    (receiver.py) and added to each variant's seated spectrum.
    """
    comp, settings = setup.params.compartment, setup.params.model["receiver"]
    if comp["outer_shell_face"] != "y0":
        raise ValueError("the reclined comparison is written for the window wall y0")
    size = comp["size"]
    wall_m = (float(size[0]), float(size[2]))
    seated_ear, reclined_ear = tuple(map(float, comp["ear_seated"])), tuple(map(float, comp["ear_reclined"]))
    delta = np.asarray(receiver.position_difference_db(
        tuple(setup.frequencies_hz.tolist()), seated_ear, reclined_ear, wall_m,
        setup.flight.outside.sound_speed_m_s, setup.flight.cabin.sound_speed_m_s, float(setup.params.model["field_incidence_limit"]),
        int(settings["directions"]), float(settings["rayleigh_up_to"]), float(settings["points_per_wavelength"])))
    reclined = {}
    for name, solution in solutions.items():
        paths = {path: np.asarray(levels) + delta for path, levels in solution["seated"]["paths_db"].items()}
        reclined[name] = rate(setup, paths)
    return dict(ear_seated_m=list(seated_ear), ear_reclined_m=list(reclined_ear), delta_db=delta.tolist(),
                energy_limit_db=receiver.energy_difference_db(seated_ear, reclined_ear, wall_m),
                solid_angle_seated_sr=receiver.solid_angle(seated_ear, wall_m),
                solid_angle_reclined_sr=receiver.solid_angle(reclined_ear, wall_m),
                rayleigh_up_to_hz=float(settings["rayleigh_up_to"]), solutions=reclined)


def octave_table(setup: Setup, solution_result: dict) -> dict:
    """Report Table 5 for one variant: octave levels incident on the shell, TL of the wall, level at the ear.
    The octave TL is incident minus transmitted (energy sums), so it weights the bands by the spectrum."""
    incident = total_db(setup.incident_db)
    transmitted = incident - np.asarray(solution_result["tl_db"])
    oct_in = metrics.octave_levels(setup.bands_hz, incident)
    oct_tr = metrics.octave_levels(setup.bands_hz, transmitted)
    return dict(octaves_hz=list(oct_in), incident_db=list(oct_in.values()),
                tl_db=[oct_in[k] - oct_tr[k] for k in oct_in],
                ear_db=list(solution_result["seated"]["octaves_db"].values()))


def closed_form(setup: Setup) -> dict:
    """Characteristic numbers of the skin and the double wall (report 3.4, 6.1)."""
    params = setup.params
    skin = params.materials["skin"]
    fuselage = params.materials["fuselage"]
    m = skin["density"] * skin["thickness"]
    props = skin_properties(params, m, setup.flight.cabin.sound_speed_m_s)
    outside_band = skin_properties(params, m, setup.flight.outside.sound_speed_m_s)["critical_band_hz"]
    sin2 = 1 - setup.geometry["cos_theta"] ** 2
    shell = params.compartment["outer_shell_face"]
    shell_area = next(face["area_m2"] for face in setup.geometry["faces"] if face["face"] == shell)
    return dict(skin_surface_mass_kg_m2=m, bending_stiffness_nm=props["bending_stiffness_nm"],
                longitudinal_wave_speed_m_s=props["longitudinal_wave_speed_m_s"],
                ring_frequency_hz=props["ring_frequency_hz"],
                critical_band_hz=props["critical_band_hz"],
                critical_band_outside_air_hz=outside_band,
                trace_matching_band_hz=[f / sin2 for f in outside_band],
                bay_f11_hz=wall.bay_fundamental_frequency(props["bending_stiffness_nm"], m, fuselage["frame_pitch"],
                                                          fuselage["stringer_pitch"]),
                modal_density_per_hz=wall.modal_density(shell_area, m, props["bending_stiffness_nm"]),
                cavity_limit_hz=wall.cavity_limit_frequency(setup.flight.cabin.sound_speed_m_s,
                                                            params.materials["cavity_depth"]))


def _air(air) -> dict:
    return dict(temperature_k=air.temperature_k, pressure_pa=air.pressure_pa, density_kg_m3=air.density_kg_m3,
                sound_speed_m_s=air.sound_speed_m_s, impedance_rayl=air.impedance_rayl)


def run(params: Params, corrections: dict | None = None) -> dict:
    """Run the chain for every variant and return a JSON-ready dict.

    Besides the main result (the corrections in model.yaml, or `corrections` overriding them) it holds the
    report as submitted (all corrections off) and a ledger that switches the corrections on one by one.
    """
    setup = build_setup(params, corrections)
    solutions = evaluate(setup)
    first = next(iter(solutions))

    off = {name: False for name in CORRECTIONS}
    ledger_steps = [("as submitted", dict(off))]
    current = dict(off)
    for name in CORRECTIONS:
        current = dict(current, **{name: True})
        ledger_steps.append((name, dict(current)))
    ledger = []
    for step, flags in ledger_steps:
        step_solutions = evaluate(build_setup(params, flags))
        ledger.append(dict(step=step, corrections=flags,
                           seated_dba={n: s["seated"]["dba"] for n, s in step_solutions.items()},
                           seated_sil_db={n: s["seated"]["sil_db"] for n, s in step_solutions.items()}))
    submitted = evaluate(build_setup(params, off))
    amm_flat = None
    if setup.corrections["amm_resonator"]:
        flat = evaluate(build_setup(params, dict(setup.corrections, amm_resonator=False)))
        amm_flat = {name: dict(tl_db=np.asarray(flat[name]["tl_db"]).tolist(), dba=flat[name]["seated"]["dba"],
                               nc=flat[name]["seated"]["nc"])
                    for name, s in solutions.items() if s["amm_gain_db"] is not None}

    incident_total = total_db(setup.incident_db)
    return dict(
        meta=dict(package="cabinsim", corrections=setup.corrections, flanking_cap_db=float(params.model["flanking_cap"])),
        bands_hz=setup.bands_hz.tolist(),
        flight=dict(outside=_air(setup.flight.outside), cabin=_air(setup.flight.cabin),
                    flight_speed_m_s=setup.flight.flight_speed_m_s),
        geometry=setup.geometry,
        source=dict(position_m=list(params.engine["position"]), acoustic_power_w=setup.spectrum.total_power_w,
                    sound_power_level_db=setup.spectrum.sound_power_level_db, bpf_hz=setup.spectrum.bpf_hz,
                    band_power_level_db=metrics.power_level_db(setup.spectrum.band_power_w).tolist(),
                    incident_db=incident_total.tolist(), incident_paths_db={k: v.tolist() for k, v in setup.incident_db.items()},
                    incident_total_db=metrics.overall_level(incident_total),
                    receiver_offset_db=receiver_offset_db(setup)),
        closed_form=closed_form(setup),
        octave_table=octave_table(setup, solutions[first]),
        sil_target_db=list(params.compartment["sil_target"]),
        solutions=solutions,
        as_submitted={name: dict(seated=dict(dba=s["seated"]["dba"], sil_db=s["seated"]["sil_db"],
                                             overall_db=s["seated"]["overall_db"], nc=s["seated"]["nc"]))
                      for name, s in submitted.items()},
        corrections_ledger=ledger,
        amm_flat=amm_flat,
        reclined=reclined_case(setup, solutions),
    )
