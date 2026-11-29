"""Formula validation: each model compared with an independent closed form, a second numerical
route, or a published reference value.

`run_checks(params)` returns one row per check:
    group, check, model, reference, unit, tolerance (relative or absolute, see `tol_kind`),
    passed, reference_source, how
Shown on the app's "Validation" page and asserted in tests/test_formula_checks.py.
Run from the command line:  python -m cabinsim.formula_checks
"""
from __future__ import annotations

import numpy as np
from scipy.special import jv

from .atmosphere import air_state, flight_condition, isa_temperature_pressure
from .cabin import maa_mpp_absorption
from .cld import cld_from_config, maximum_loss_factor, optimum_shear_parameter, ungar_loss_factor
from .materials import Plate, solid_plate
from .metrics import NC_CURVES, NC_OCTAVES_HZ, a_weighting_db, loudness_sone, noise_criterion, speech_interference_level
from .params import Params, load_params
from .sidewall.closed_form import (bay_fundamental_frequency, coincidence_frequency, mass_air_mass_frequency,
                                   normal_incidence_mass_law_db)
from .sidewall.tmm import AirLayer, PlateLayer, incident_transmission

THIRDS_HZ = np.array([25, 31.5, 40, 50, 63, 80, 100, 125, 160, 200, 250, 315, 400, 500, 630, 800, 1000, 1250,
                      1600, 2000, 2500, 3150, 4000, 5000, 6300, 8000, 10000])


def _row(group, check, model, reference, unit, tol, source, how, tol_kind="rel"):
    model, reference = float(model), float(reference)
    error = abs(model - reference) / abs(reference) if tol_kind == "rel" else abs(model - reference)
    return dict(group=group, check=check, model=model, reference=reference, unit=unit, tolerance=tol,
                tol_kind=tol_kind, error=error, passed=bool(error <= tol), reference_source=source, how=how)


def _limp(mass: float) -> Plate:
    return Plate(surface_mass_kg_m2=mass, bending_stiffness_nm=1e-9, loss_factor=0.0)


def _crandall_alpha(f, d, t, sigma, depth, air):
    """MPP absorption from Crandall's exact tube solution (Bessel functions) + Maa's end corrections."""
    omega = 2 * np.pi * f
    rho, c, mu = air.density_kg_m3, air.sound_speed_m_s, air.dynamic_viscosity_pa_s
    x = d / 2 * np.sqrt(omega * rho / mu) * np.sqrt(-1j)
    tube = 1j * omega * rho * t / (1 - 2 * jv(1, x) / (x * jv(0, x)))
    ends = np.sqrt(2 * omega * rho * mu) / 2 * 2 + 1j * omega * rho * 0.85 * d   # Maa: 2 x Rs/2 and 0.85 d mass end correction
    z = (tube + ends) / (sigma * rho * c) - 1j / np.tan(omega * depth / c)
    return 4 * z.real / ((1 + z.real) ** 2 + z.imag**2)


def run_checks(params: Params | None = None) -> list[dict]:
    p = params or load_params()
    rows: list[dict] = []
    flight = flight_condition(p.flight)
    cabin, outside = flight.cabin, flight.outside

    # ---------------------------------------------------------------- atmosphere
    t36, p36 = isa_temperature_pressure(10972.8)
    rows.append(_row("Atmosphere", "ISA temperature, 36 000 ft", t36, 216.83, "K", 0.001, "ICAO Doc 7488 table",
                     "T0 - L h"))
    rows.append(_row("Atmosphere", "ISA pressure, 36 000 ft", p36, 22_733, "Pa", 0.002, "ICAO Doc 7488 table",
                     "p0 (T/T0)^(g/RL)"))
    sea = air_state(288.15, 101_325)
    rows.append(_row("Atmosphere", "Speed of sound, sea level", sea.sound_speed_m_s, 340.29, "m/s", 0.001,
                     "ICAO Doc 7488 table", "sqrt(gamma R T)"))
    rows.append(_row("Atmosphere", "Air density, sea level", sea.density_kg_m3, 1.2250, "kg/m^3", 0.001,
                     "ICAO Doc 7488 table", "p / (R T)"))

    # ---------------------------------------------------------------- skin and walls
    skin_cfg = next(s for s in p.solutions.values())["skin"]
    solid = p.materials["solids"][skin_cfg["material"]]
    skin = solid_plate(solid, skin_cfg["thickness"])
    f11 = bay_fundamental_frequency(skin.bending_stiffness_nm, skin.surface_mass_kg_m2,
                                    p.fuselage["frame_pitch"], p.fuselage["stringer_pitch"])
    rows.append(_row("Skin and walls", "Bay f11, flat and unpressurised", f11, 335.0, "Hz", 0.02,
                     "Report AS-6 (335 Hz)", "(pi/2) sqrt(D/m) (1/a^2 + 1/b^2)"))

    # mass law: TMM of a limp wall at normal incidence vs the two-medium closed form
    m = 10.0
    for f in (500.0, 2000.0):
        tau = incident_transmission([PlateLayer(_limp(m))], f, np.array([0.0]), 0.0, outside, cabin)[0]
        closed = normal_incidence_mass_law_db(np.array([f]), m, outside.impedance_rayl, cabin.impedance_rayl)[0]
        rows.append(_row("Skin and walls", f"Mass law, 10 kg/m^2, {f:.0f} Hz", -10 * np.log10(tau), closed, "dB", 0.05,
                         "Closed form (Fahy & Gardonio 2007)", "TMM vs 10 log[((Z1+Z2)^2 + (w m)^2)/(4 Z1 Z2)]",
                         tol_kind="abs"))

    # coincidence: TL dip of a flat thin plate at 60 deg must sit at f_c / sin^2(theta)
    flat = Plate(surface_mass_kg_m2=skin.surface_mass_kg_m2, bending_stiffness_nm=skin.bending_stiffness_nm,
                 loss_factor=0.01)
    fc = coincidence_frequency(sea.sound_speed_m_s, flat.surface_mass_kg_m2, flat.bending_stiffness_nm)
    theta = np.deg2rad(60.0)
    grid = np.geomspace(0.8, 1.2, 801) * fc / np.sin(theta) ** 2
    tau = [incident_transmission([PlateLayer(flat)], f, np.array([theta]), 0.0, sea, sea)[0] for f in grid]
    rows.append(_row("Skin and walls", "Coincidence dip at 60 deg (f_c / sin^2)", grid[int(np.argmax(tau))],
                     fc / np.sin(theta) ** 2, "Hz", 0.005, "Cremer (1942); Fahy & Gardonio 2007",
                     "TMM peak of tau vs c^2/(2 pi sin^2) sqrt(m/D)"))

    # mass-air-mass: tau peak of two limp walls with an air gap vs closed-form f0
    m1, m2, gap = skin.surface_mass_kg_m2, 2.0, p.fuselage["sidewall_depth"]
    f0 = mass_air_mass_frequency(m1, m2, gap, cabin.pressure_pa)
    grid = np.geomspace(0.7, 1.3, 1201) * f0
    stack = [PlateLayer(_limp(m1)), AirLayer(gap), PlateLayer(_limp(m2))]
    tau = [incident_transmission(stack, f, np.array([0.0]), 0.0, cabin, cabin)[0] for f in grid]
    rows.append(_row("Skin and walls", "Mass-air-mass resonance f0", grid[int(np.argmax(tau))], f0, "Hz", 0.03,
                     "Closed form (Fahy & Gardonio 2007)",
                     "TMM peak of tau vs sqrt(gamma p (m1+m2)/(d m1 m2))/2pi; the closed form ignores the gap's own "
                     "air mass and the mass-law slope, which move the peak 1-3 % lower"))

    # ---------------------------------------------------------------- CLD (RKU)
    cld_solution = next((s for s in p.solutions.values() if (s["skin"].get("cld") or {}).get("enabled")), None)
    if cld_solution is not None:
        layers = cld_from_config(cld_solution["skin"], p.materials)
        from dataclasses import replace
        undamped = replace(layers, base_loss_factor=0.0, foil_loss_factor=0.0, coverage=1.0)
        s = undamped.solve([125.0, 500.0, 2000.0])
        y = undamped.geometric_parameter
        for f, g, eta in zip(s["frequency_hz"], s["shear_parameter"], s["treated_loss_factor"]):
            rows.append(_row("CLD (RKU)", f"Treated loss factor, {f:.0f} Hz", eta, ungar_loss_factor(y, g, undamped.core_loss_factor),
                             "-", 1e-6, "Ungar closed form (Nashif et al. 1985, ch. 6)",
                             "complex B* vs Y g beta / (1 + (2+Y) g + (1+Y)(1+beta^2) g^2)"))
        g = np.geomspace(1e-3, 1e3, 20001)
        eta = ungar_loss_factor(y, g, undamped.core_loss_factor)
        rows.append(_row("CLD (RKU)", "Optimum shear parameter", g[int(np.argmax(eta))],
                         optimum_shear_parameter(y, undamped.core_loss_factor), "-", 0.002,
                         "Ross, Kerwin & Ungar (1959)", "numeric max vs 1/sqrt((1+Y)(1+beta^2))"))
        rows.append(_row("CLD (RKU)", "Maximum loss factor", eta.max(), maximum_loss_factor(y, undamped.core_loss_factor),
                         "-", 1e-4, "Ross, Kerwin & Ungar (1959)", "numeric max vs Y beta/(2+Y+2/g_opt)"))
        rows.append(_row("CLD (RKU)", "Added mass at report coverage", layers.added_mass_kg_m2, 0.40, "kg/m^2", 0.05,
                         "Report Table 8 (0.40 kg/m^2)", "coverage (rho2 h2 + rho3 h3)"))

    # ---------------------------------------------------------------- MPP
    mpp = next((s["mpp"] for s in p.solutions.values() if (s.get("mpp") or {}).get("enabled")), None)
    if mpp is not None:
        f = np.geomspace(100, 6000, 1500)
        maa = maa_mpp_absorption(f, mpp["hole_diameter"], mpp["plate_thickness"], mpp["porosity"], mpp["cavity_depth"], cabin)
        exact = _crandall_alpha(f, mpp["hole_diameter"], mpp["plate_thickness"], mpp["porosity"], mpp["cavity_depth"], cabin)
        rows.append(_row("Absorbers", "MPP peak frequency (Maa vs Crandall)", f[np.argmax(maa)], f[np.argmax(exact)], "Hz",
                         0.05, "Crandall (1926) exact tube solution", "Maa approximation vs Bessel-function impedance"))
        rows.append(_row("Absorbers", "MPP peak absorption (Maa vs Crandall)", maa.max(), exact.max(), "-", 0.05,
                         "Crandall (1926) exact tube solution", "same", tol_kind="abs"))

    # ---------------------------------------------------------------- metrics
    for f, ref in ((63.0, -26.2), (125.0, -16.1), (1000.0, 0.0), (4000.0, 1.0)):
        rows.append(_row("Metrics", f"A-weighting at {f:.0f} Hz", a_weighting_db(np.array([f]))[0], ref, "dB", 0.1,
                         "IEC 61672-1 table", "analytic A-filter", tol_kind="abs"))
    flat60 = np.full(len(THIRDS_HZ), 60.0 - 10 * np.log10(3))       # 60 dB in every octave
    rows.append(_row("Metrics", "SIL of a flat 60 dB octave spectrum", speech_interference_level(THIRDS_HZ, flat60),
                     60.0, "dB", 0.05, "ANSI S3.14 (mean of 500-4k octaves)", "from 1/3 octaves", tol_kind="abs"))
    curve = NC_CURVES[40]
    thirds = np.full(len(THIRDS_HZ), -60.0)
    for octave, level in zip(NC_OCTAVES_HZ, curve):
        for k in (-1, 0, 1):
            idx = np.argmin(np.abs(THIRDS_HZ - octave * 2 ** (k / 3)))
            thirds[idx] = level - 10 * np.log10(3) - 0.01
    rows.append(_row("Metrics", "NC of a spectrum on the NC-40 curve", noise_criterion(THIRDS_HZ, thirds)["nc"], 40, "-",
                     0.0, "ANSI/ASA S12.2", "tangency rule", tol_kind="abs"))
    try:   # 1 kHz tone at 40 dB through 1/3-octave filters (with their skirts), as ISO 532-1 does it
        from mosqito.sound_level_meter import noct_spectrum
        fs = 48_000
        t = np.arange(2 * fs) / fs
        signal = np.sqrt(2) * 2e-5 * 10 ** (40 / 20) * np.sin(2 * np.pi * 1000 * t)
        spectrum, centres = noct_spectrum(signal, fs, fmin=24, fmax=12600)
        levels = 20 * np.log10(np.maximum(spectrum, 1e-12) / 2e-5)
        rows.append(_row("Metrics", "Loudness of a 1 kHz, 40 dB tone", loudness_sone(centres, levels, field="free"),
                         1.0, "sone", 0.02, "ISO 532-1 definition (1 sone)", "Zwicker method from 1/3 octaves"))
    except ImportError:
        pass
    return rows


# HAW Hamburg, A320ceo sidewall panel (Plaumann et al., SAVE): structure-borne / airborne power above each cut-off
HAW_A320_BRIDGE_AIR_RATIO = {300: 3.2, 1000: 0.3, 3000: 1.7}


def bridge_air_ratios(results: dict, solution: str) -> list[dict]:
    """Model bridge/airborne transmitted power above 300 Hz, 1 kHz and 3 kHz (equal incident power per band),
    next to the HAW Hamburg A320 measurement. Indicative only: aircraft, wall and excitation differ."""
    bands = np.asarray(results["bands_hz"])
    tl = results["solutions"][solution]["tl_diffuse_db"]
    air, bridge = 10 ** (-np.asarray(tl["air"]) / 10), 10 ** (-np.asarray(tl["bridge"]) / 10)
    return [dict(above_hz=cut, model=float(bridge[bands > cut].sum() / air[bands > cut].sum()), haw_a320=ratio)
            for cut, ratio in HAW_A320_BRIDGE_AIR_RATIO.items()]


def main() -> None:
    rows = run_checks()
    for r in rows:
        mark = "ok  " if r["passed"] else "FAIL"
        print(f"{mark} {r['group']:<15} {r['check']:<45} model {r['model']:12.5g}  reference {r['reference']:12.5g} {r['unit']}")
    print(f"{sum(r['passed'] for r in rows)}/{len(rows)} passed")


if __name__ == "__main__":
    main()
