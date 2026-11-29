"""Write results to JSON and CSV (as files, or as text for download buttons)."""
from __future__ import annotations

import csv
import io
import json
from pathlib import Path

import numpy as np


def _to_builtin(value):
    """Convert numpy types so json can write them."""
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, (np.floating, np.integer)):
        return value.item()
    if isinstance(value, np.bool_):
        return bool(value)
    raise TypeError(f"cannot serialise {type(value)}")


def json_text(results: dict) -> str:
    return json.dumps(results, indent=1, default=_to_builtin)


def spectra_table(results: dict) -> dict[str, list[float]]:
    """Columns: band, level incident on the shell, then TL and the seated / reclined ear level of each variant."""
    columns: dict[str, list[float]] = {"band_hz": list(results["bands_hz"]),
                                       "incident_db": list(results["source"]["incident_db"])}
    for name, solution in results["solutions"].items():
        columns[f"{name}_tl_db"] = solution["tl_db"]
        columns[f"{name}_seated_db"] = solution["seated"]["total_db"]
        columns[f"{name}_reclined_db"] = solution["reclined"]["total_db"]
    return columns


def spectra_csv_text(results: dict) -> str:
    columns = spectra_table(results)
    buffer = io.StringIO()
    writer = csv.writer(buffer, lineterminator="\n")
    writer.writerow(list(columns))
    for i in range(len(results["bands_hz"])):
        writer.writerow([f"{values[i]:g}" if key == "band_hz" else f"{values[i]:.2f}" for key, values in columns.items()])
    return buffer.getvalue()


def summary_rows(results: dict) -> list[dict]:
    """One row per variant and position (report Table 9), with the as-submitted values next to them."""
    rows = []
    for name, solution in results["solutions"].items():
        for position in ("seated", "reclined"):
            r = solution[position]
            submitted = results["as_submitted"][name][position]
            rows.append(dict(variant=name, label=solution["label"], position=position, dba=r["dba"],
                             dba_as_submitted=submitted["dba"], sil_db=r["sil_db"],
                             sil_db_as_submitted=submitted["sil_db"], overall_db=r["overall_db"],
                             loudness_sone=r["loudness_sone"], nc=r["nc"], nc_band_hz=r["nc_band_hz"],
                             rc=r["rc"], rc_tag=r["rc_tag"], added_mass_kg_m2=solution["added_kg_m2"],
                             added_mass_kg=solution["added_kg"], fuel_kg=solution["fuel_kg"]))
    return rows


def summary_csv_text(results: dict) -> str:
    rows = summary_rows(results)
    buffer = io.StringIO()
    writer = csv.DictWriter(buffer, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    for row in rows:
        writer.writerow({k: (f"{v:.2f}" if isinstance(v, float) else v) for k, v in row.items()})
    return buffer.getvalue()


def _write_text(text: str, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def write_json(results: dict, path: Path) -> None:
    _write_text(json_text(results), path)


def write_spectra_csv(results: dict, path: Path) -> None:
    _write_text(spectra_csv_text(results), path)


def write_summary_csv(results: dict, path: Path) -> None:
    _write_text(summary_csv_text(results), path)


def write_figures(results: dict, folder: Path, dpi: int = 160) -> list[Path]:
    """Save every figure of `cabinsim.plots` as PNG; needs matplotlib (pip install .[plots])."""
    import matplotlib.pyplot as plt

    from .plots import all_figures

    folder.mkdir(parents=True, exist_ok=True)
    written = []
    for name, figure in all_figures(results).items():
        path = folder / f"{name}.png"
        figure.savefig(path, dpi=dpi)
        plt.close(figure)
        written.append(path)
    return written
