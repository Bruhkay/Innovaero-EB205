"""Command line:  python -m cabinsim.run [--as-submitted] [--plots] [--out out] [--config-dir DIR]

Runs the report model for every variant, prints the report's tables (4, 5, 8, 9) with the corrections,
and writes out/results.json, out/spectra.csv and out/summary.csv (PNG figures with --plots).
"""
from __future__ import annotations

import argparse
from pathlib import Path

from .export import write_figures, write_json, write_spectra_csv, write_summary_csv
from .model import CORRECTIONS, run
from .params import load_params


def _nc(value) -> str:
    return f"{value}" if isinstance(value, str) else f"NC-{value}"


def print_report(results: dict) -> None:
    g, s, cf = results["geometry"], results["source"], results["closed_form"]
    flags = results["meta"]["corrections"]
    print("\nCorrections to the report:", ", ".join(f"{k} {'on' if v else 'off'}" for k, v in flags.items()))

    print(f"\nGeometry (report Table 4)  source {s['position_m']} m, outer shell = {g['dominant']}")
    print(f"{'face':<28}{'r [m]':>7}{'theta':>7}{'S [m2]':>8}{'S cos':>7}{'share':>7}")
    for face in g["faces"]:
        print(f"{face['name']:<28}{face['distance_m']:7.2f}{face['incidence_deg']:7.1f}{face['area_m2']:8.1f}"
              f"{face['projected_area_m2']:7.2f}{100 * face['share']:6.1f}%")
    print(f"carrying every lit face would add {g['all_faces_delta_db']:.1f} dB (only the outer shell is carried)")

    print(f"\nSource: W = {s['acoustic_power_w']:.0f} W, Lw = {s['sound_power_level_db']:.1f} dB re 1 pW, "
          f"BPF {s['bpf_hz']:.0f} Hz, incident on the shell {s['incident_total_db']:.1f} dB")
    print(f"Skin: f_r {cf['ring_frequency_hz']:.0f} Hz, critical band {cf['critical_band_hz'][0]:.0f}-"
          f"{cf['critical_band_hz'][1]:.0f} Hz, bay f11 {cf['bay_f11_hz']:.0f} Hz, modal density "
          f"{cf['modal_density_per_hz']:.2f} /Hz, cavity limit f_l {cf['cavity_limit_hz']:.0f} Hz")
    print(f"Receiver offset (corrections): {s['receiver_offset_db']:+.2f} dB")

    t = results["octave_table"]
    first = next(iter(results["solutions"]))
    print(f"\nOctave levels, {results['solutions'][first]['label']} (report Table 5)")
    print(f"{'octave [Hz]':<20}" + "".join(f"{f:>7}" for f in t["octaves_hz"]))
    for key, label in (("incident_db", "incident on shell"), ("tl_db", "TL of the wall"), ("ear_db", "level at the ear")):
        print(f"{label:<20}" + "".join(f"{v:7.1f}" for v in t[key]))

    print("\nVariants at the seated ear (report Tables 8 and 9). 'report' = the same model with every correction off.")
    print(f"{'variant':<18}{'dB(A)':>7}{'report':>8}{'SIL':>7}{'report':>8}{'overall':>8}{'sone':>6}"
          f"{'NC':>8}{'@Hz':>6}{'RC':>8}{'f0 Hz':>7}{'kg/m2':>7}{'kg':>7}{'fuel kg':>8}")
    for name, sol in results["solutions"].items():
        r, sub = sol["seated"], results["as_submitted"][name]["seated"]
        f0 = f"{sol['mass_air_mass_hz']:7.0f}" if sol["mass_air_mass_hz"] else f"{'-':>7}"
        print(f"{sol['label']:<18}{r['dba']:7.1f}{sub['dba']:8.1f}"
              f"{r['sil_db']:7.1f}{sub['sil_db']:8.1f}{r['overall_db']:8.1f}{r['loudness_sone']:6.1f}"
              f"{_nc(r['nc']):>8}{r['nc_band_hz']:6.0f}{str(r['rc']) + '(' + r['rc_tag'] + ')':>8}"
              f"{f0}{sol['added_kg_m2']:7.2f}{sol['added_kg']:7.1f}{sol['fuel_kg']:8.0f}")

    for name, flat in (results.get("amm_flat") or {}).items():
        sol = results["solutions"][name]
        tuning = ", ".join(f"{t:.0f}" for t in sol["amm_tuning_hz"])
        print(f"metamaterial computed (resonators tuned to {tuning} Hz): {sol['label']} "
              f"{sol['seated']['dba']:.1f} dB(A); with the report's flat +8 dB it would be {flat['dba']:.1f}")

    print("\nCorrections ledger: seated dB(A) as each correction is switched on (docs/CORRECTIONS.md)")
    names = list(results["solutions"])
    print(f"{'step':<20}" + "".join(f"{results['solutions'][n]['label'][:16]:>18}" for n in names))
    for step in results["corrections_ledger"]:
        print(f"{step['step']:<20}" + "".join(f"{step['seated_dba'][n]:18.1f}" for n in names))

    r = results["reclined"]
    print(f"\nReclined (lying) passenger, task A5: ear {r['ear_seated_m']} -> {r['ear_reclined_m']} m, finite window "
          f"wall (Rayleigh up to {r['rayleigh_up_to_hz']:.0f} Hz, energy limit {r['energy_limit_db']:+.1f} dB above)")
    print(f"band change {min(r['delta_db']):+.1f} to {max(r['delta_db']):+.1f} dB (report AS-9 assumed +2 dB)")
    print(f"{'variant':<18}{'seated':>8}{'lying':>8}{'change':>8}{'SIL lying':>11}{'NC seated':>11}{'NC lying':>10}   dB(A), dB")
    for name, sol in results["solutions"].items():
        seated, lying = sol["seated"], r["solutions"][name]
        print(f"{sol['label']:<18}{seated['dba']:8.1f}{lying['dba']:8.1f}{lying['dba'] - seated['dba']:+8.1f}"
              f"{lying['sil_db']:11.1f}{_nc(seated['nc']):>11}{_nc(lying['nc']):>10}")


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description="EB205 VIP compartment noise model (report method with corrections)")
    parser.add_argument("--config-dir", type=Path, default=None, help="folder with the YAML files (default: built-in)")
    parser.add_argument("--out", type=Path, default=Path("out"), help="output folder (default: ./out)")
    parser.add_argument("--as-submitted", action="store_true", help="switch every correction off (the report as submitted)")
    parser.add_argument("--plots", action="store_true", help="also save all figures as PNG in OUT/figures")
    args = parser.parse_args(argv)

    params = load_params(args.config_dir)
    results = run(params, {name: False for name in CORRECTIONS} if args.as_submitted else None)
    write_json(results, args.out / "results.json")
    write_spectra_csv(results, args.out / "spectra.csv")
    write_summary_csv(results, args.out / "summary.csv")
    print_report(results)
    print(f"\nwritten: {args.out / 'results.json'}, spectra.csv, summary.csv")
    if args.plots:
        figures = write_figures(results, args.out / "figures")
        print(f"written: {len(figures)} figures in {args.out / 'figures'}")


if __name__ == "__main__":
    main()
