"""Figures for the results dict of `cabinsim.model.run` (the report's Figures 1, 3, 4, 5 and Table 9).

Every function takes the results dict and returns a matplotlib Figure, so the same figures are used by
the Streamlit app, notebooks and `python -m cabinsim.run --plots`.
Colours follow the variant (fixed order in solutions.yaml), never its rank in a filtered list.
"""
from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.figure import Figure  # noqa: E402

from .metrics import NC_CURVES, NC_OCTAVES_HZ  # noqa: E402

# Validated categorical palette (light surface), fixed order   [dataviz reference palette]
SERIES_COLORS = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"]
SURFACE, INK, INK_SECONDARY, GRID, AXIS = "#fcfcfb", "#0b0b0b", "#52514e", "#e1e0d9", "#c3c2b7"
REFERENCE = "#8f8e86"          # neutral ink for reference lines (incident field, NC curves, limits)
LINE_WIDTH = 2.0
MARKER_SIZE = 6.0
OCTAVE_TICKS = [31.5, 63, 125, 250, 500, 1000, 2000, 4000, 8000]

STYLE = {
    "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
    "axes.edgecolor": AXIS, "axes.labelcolor": INK_SECONDARY, "xtick.color": INK_SECONDARY,
    "ytick.color": INK_SECONDARY, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.7,
    "grid.linestyle": "-", "axes.spines.top": False, "axes.spines.right": False, "font.size": 9.5,
    "axes.titlesize": 11, "axes.titleweight": "bold", "axes.titlecolor": INK, "axes.titlelocation": "left",
    "legend.frameon": False, "lines.linewidth": LINE_WIDTH, "lines.solid_capstyle": "round",
}


def solution_colors(results: dict, order: list[str] | None = None) -> dict[str, str]:
    """Colour per variant key. Pass the full variant order so colours stay stable when some are hidden."""
    names = order or list(results["solutions"])
    return {name: SERIES_COLORS[i % len(SERIES_COLORS)] for i, name in enumerate(names)}


def _new_figure(width: float = 8.0, height: float = 4.2, ncols: int = 1, **kwargs) -> tuple[Figure, np.ndarray]:
    with plt.rc_context(STYLE):
        fig, axes = plt.subplots(1, ncols, figsize=(width, height), constrained_layout=True, squeeze=False, **kwargs)
    for ax in axes[0]:
        _apply_style(ax)
    return fig, axes[0]


def _apply_style(ax) -> None:
    """Re-apply style items that rc_context does not carry onto existing axes."""
    ax.set_facecolor(SURFACE)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(AXIS)
    ax.tick_params(colors=INK_SECONDARY)
    ax.grid(True, color=GRID, linewidth=0.7, linestyle="-")
    ax.set_axisbelow(True)
    ax.xaxis.label.set_color(INK_SECONDARY)
    ax.yaxis.label.set_color(INK_SECONDARY)


def _title(ax, text: str) -> None:
    ax.set_title(text, loc="left", color=INK, fontweight="bold", fontsize=11)


def _band_axis(ax, label: str = "1/3-octave band (Hz)", ticks: list[float] = OCTAVE_TICKS) -> None:
    ax.set_xscale("log")
    ax.set_xticks(ticks)
    ax.set_xticklabels([f"{t:g}" if t < 1000 else f"{t / 1000:g}k" for t in ticks])
    ax.minorticks_off()
    ax.set_xlabel(label)


def _legend(ax, **kwargs) -> None:
    legend = ax.legend(frameon=False, **kwargs)
    for text in legend.get_texts():
        text.set_color(INK)


def _line(ax, x, y, color: str, label: str, **kwargs) -> None:
    ax.plot(x, y, color=color, lw=LINE_WIDTH, marker="o", ms=MARKER_SIZE, mec=SURFACE, mew=1.5,
            label=label, solid_joinstyle="round", **kwargs)


def _selected(results: dict, names: list[str] | None) -> list[str]:
    return [n for n in (names or list(results["solutions"])) if n in results["solutions"]]


def _marker(ax, x: float, text: str) -> None:
    """Thin vertical reference line with a small label at the bottom."""
    ax.axvline(x, color=REFERENCE, lw=0.9, ls=":")
    ax.annotate(text, (x, 0.02), xycoords=("data", "axes fraction"), rotation=90, xytext=(3, 0),
                textcoords="offset points", color=INK_SECONDARY, fontsize=8, va="bottom")


# ------------------------------------------------------------------ Figure 1: geometry
def geometry_figure(results: dict) -> Figure:
    """Plan (x-y) and section (y-z) of the compartment with the source direction (report Figure 1, task Figure 1)."""
    g = results["geometry"]
    source = np.asarray(results["source"]["position_m"], float)
    lx, ly, lz = g["size_m"]
    fig, axes = _new_figure(9.0, 4.2, ncols=2)
    shell = next(f for f in g["faces"] if f["face"] == g["dominant"])
    for ax, (i, j), (u, v), labels in ((axes[0], (0, 1), (lx, ly), ("x, forward (m)", "y, inboard (m)")),
                                       (axes[1], (1, 2), (ly, lz), ("y, inboard (m)", "z, up (m)"))):
        ax.add_patch(plt.Rectangle((0, 0), u, v, facecolor=GRID, edgecolor=AXIS, lw=1.0))
        ax.plot([0, u] if i == 0 else [0, 0], [0, 0] if i == 0 else [0, v], color=SERIES_COLORS[1], lw=3.5,
                solid_capstyle="butt", label="outer shell (window wall, y = 0)")
        centre = np.array([lx / 2, 0.0, lz / 2])
        ax.annotate("", xy=(centre[i], centre[j]), xytext=(source[i], source[j]),
                    arrowprops=dict(arrowstyle="->", color=INK_SECONDARY, lw=1.2))
        ax.plot(source[i], source[j], marker="o", ms=8, color=INK, mec=SURFACE, mew=1.5, ls="none")
        ax.annotate(f"engine [{source[0]:g}; {source[1]:g}; {source[2]:g}] m", (source[i], source[j]),
                    xytext=(6, -12), textcoords="offset points", color=INK_SECONDARY, fontsize=8.5)
        ax.set_xlabel(labels[0])
        ax.set_ylabel(labels[1])
        ax.set_aspect("equal")
        ax.margins(0.08, 0.15)
    _title(axes[0], "Plan: the engine sees the window wall")
    _title(axes[1], "Section")
    axes[0].annotate(f"r = {g['distance_m']:.2f} m, theta = {g['incidence_deg']:.1f} deg\n"
                     f"window wall {100 * shell['share']:.0f} % of the lit projected area",
                     (0.02, 0.98), xycoords="axes fraction", va="top", color=INK, fontsize=8.5)
    _legend(axes[0], loc="center right", fontsize=8.5)
    return fig


# ------------------------------------------------------------------ Figure 3: transmission loss
def transmission_loss_figure(results: dict, names: list[str] | None = None, colors: dict | None = None) -> Figure:
    """TL of the treated variants over the bare shell (report Figure 3), and below it how much more each
    variant blocks than the bare shell at the ear (wall + active trim)."""
    bands = np.asarray(results["bands_hz"])
    colors = colors or solution_colors(results)
    cf = results["closed_form"]
    reference = next(iter(results["solutions"]))                  # the bare shell (first variant, V0)
    base = results["solutions"][reference]
    treated = [n for n in _selected(results, names) if n != reference]
    with plt.rc_context(STYLE):
        fig, (top, bottom) = plt.subplots(2, 1, figsize=(8.5, 7.2), sharex=True, constrained_layout=True,
                                          gridspec_kw=dict(height_ratios=[3, 2]))
    for ax in (top, bottom):
        _apply_style(ax)
        low, high = cf["critical_band_hz"]
        ax.axvspan(low, high, color=GRID, zorder=0)
        for f in [results["solutions"][n]["mass_air_mass_hz"] for n in treated[:1] if results["solutions"][n]["mass_air_mass_hz"]] \
                + [cf["ring_frequency_hz"], cf["cavity_limit_hz"]]:
            ax.axvline(f, color=REFERENCE, lw=0.9, ls=":")
    top.annotate("critical band", ((low * high) ** 0.5, 0.97), xycoords=("data", "axes fraction"), ha="center",
                 va="top", color=INK_SECONDARY, fontsize=8)
    for f, text in ([(results["solutions"][treated[0]]["mass_air_mass_hz"], "f0")] if treated and
                    results["solutions"][treated[0]]["mass_air_mass_hz"] else []) + \
            [(cf["ring_frequency_hz"], "fr"), (cf["cavity_limit_hz"], "fl")]:
        top.annotate(f"{text} {f:.0f}", (f, 0.02), xycoords=("data", "axes fraction"), rotation=90, xytext=(3, 0),
                     textcoords="offset points", color=INK_SECONDARY, fontsize=8, va="bottom")

    # top: TL, the bare shell as a neutral reference line
    top.plot(bands, base["tl_db"], color=REFERENCE, lw=LINE_WIDTH, ls=(0, (1, 2)),
             label=f"{base['label']} (reference)")
    drawn: list[np.ndarray] = []
    for name in treated:
        solution = results["solutions"][name]
        tl = np.asarray(solution["tl_db"])
        if any(np.allclose(tl, other) for other in drawn):         # same wall as an earlier variant: dashed on top
            top.plot(bands, tl, color=colors[name], lw=LINE_WIDTH, ls=(0, (4, 4)),
                     label=f"{solution['label']} (same wall; active control acts at the ear)")
        else:
            _line(top, bands, tl, colors[name], solution["label"])
        drawn.append(tl)
    top.set_ylabel("Transmission loss (dB)")
    _title(top, "Transmission loss of the sidewall")
    _legend(top, loc="upper left")

    # bottom: how much more than the bare shell each variant blocks, at the ear
    base_ear = np.asarray(base["seated"]["total_db"])
    bottom.axhline(0.0, color=AXIS, lw=1.0)
    for name in treated:
        solution = results["solutions"][name]
        _line(bottom, bands, base_ear - np.asarray(solution["seated"]["total_db"]), colors[name], solution["label"])
    reductions = [base_ear - np.asarray(results["solutions"][n]["seated"]["total_db"]) for n in treated]
    if len(reductions) > 1:                                         # where every treated wall is the same
        same = np.all([np.isclose(r, reductions[0], atol=0.05) for r in reductions], axis=0) & (bands >= 300)
        if same.any():
            first = bands[same][0]
            bottom.annotate(f"from {first:g} Hz all variants the same:\nmetamaterial and active trim act lower",
                            (first, 0.97), xycoords=("data", "axes fraction"),
                            xytext=(4, 0), textcoords="offset points", va="top", color=INK_SECONDARY, fontsize=8)
    _band_axis(bottom)
    bottom.set_ylabel(f"More than {base['label'].split()[0]} (dB)")
    _title(bottom, f"Reduction over the {base['label']} at the ear (wall + active trim)")
    _legend(bottom, loc="center right", fontsize=8.5)
    return fig


# ------------------------------------------------------------------ Figure 4: band spectra at the ear
def spectra_figure(results: dict, names: list[str] | None = None, colors: dict | None = None) -> Figure:
    """Incident level on the shell and the level at the ear of each variant (report Figure 4)."""
    bands = np.asarray(results["bands_hz"])
    colors = colors or solution_colors(results)
    fig, (ax,) = _new_figure(8.5, 4.4)
    ax.plot(bands, results["source"]["incident_db"], color=REFERENCE, lw=LINE_WIDTH,
            label=f"incident on the shell ({results['source']['incident_total_db']:.1f} dB)")
    for name in _selected(results, names):
        solution = results["solutions"][name]
        _line(ax, bands, solution["seated"]["total_db"], colors[name],
              f"{solution['label']} ({solution['seated']['dba']:.1f} dB(A))")
    _band_axis(ax)
    ax.set_ylabel("Band level (dB re 20 µPa)")
    _title(ax, "Band spectra at the seated passenger's ear")
    _legend(ax, loc="lower left", fontsize=8.5)
    return fig


# ------------------------------------------------------------------ Figure 5: NC curves
def nc_figure(results: dict, names: list[str] | None = None, colors: dict | None = None) -> Figure:
    """Octave spectra at the ear over the NC curves (report Figure 5)."""
    colors = colors or solution_colors(results)
    fig, (ax,) = _new_figure(8.5, 4.6)
    octaves = np.asarray(NC_OCTAVES_HZ, float)
    for rating in (40, 45, 50, 55, 60, 65, 70):
        ax.plot(octaves, NC_CURVES[rating], color=REFERENCE, lw=0.8, ls="--")
        ax.annotate(f"NC-{rating}", (octaves[-1], NC_CURVES[rating][-1]), xytext=(4, 0), textcoords="offset points",
                    va="center", color=INK_SECONDARY, fontsize=8, annotation_clip=False)
    for name in _selected(results, names):
        solution = results["solutions"][name]
        r = solution["seated"]
        levels = [r["octaves_db"][str(int(f))] for f in octaves]
        nc = r["nc"] if isinstance(r["nc"], str) else f"NC-{r['nc']}"
        _line(ax, octaves, levels, colors[name], f"{solution['label']}: {nc} at {r['nc_band_hz']:g} Hz, "
                                                 f"RC {r['rc']}({r['rc_tag']})")
    _band_axis(ax, "Octave band (Hz)", [63, 125, 250, 500, 1000, 2000, 4000, 8000])
    ax.set_ylabel("Octave level (dB re 20 µPa)")
    _title(ax, "Octave spectra on the NC curves, seated")
    _legend(ax, loc="lower left", fontsize=8.5)
    return fig


# ------------------------------------------------------------------ Table 9 as bars
def ratings_figure(results: dict, names: list[str] | None = None, colors: dict | None = None) -> Figure:
    """dB(A) and SIL of each variant at the seated ear; SIL with the VIP target band."""
    colors = colors or solution_colors(results)
    selected = _selected(results, names)
    fig, axes = _new_figure(9.5, 4.4, ncols=2)
    for ax, key, title in ((axes[0], "dba", "A-weighted level (dB(A))"), (axes[1], "sil_db", "Speech interference level (dB)")):
        values = []
        for i, name in enumerate(selected):
            solution = results["solutions"][name]
            value = solution["seated"][key]
            values.append(value)
            ax.bar(i, value, width=0.6, color=colors[name], edgecolor=SURFACE, linewidth=2)
            ax.annotate(f"{value:.1f}", (i, value), xytext=(0, 3), textcoords="offset points", ha="center",
                        color=INK, fontsize=8)
        if key == "sil_db":
            low, high = results["sil_target_db"]
            ax.axhspan(low, high, color=GRID, zorder=0)
            ax.annotate(f"VIP target {low:.0f}-{high:.0f} dB", (1.0, high), xycoords=("axes fraction", "data"),
                        xytext=(-4, 3), textcoords="offset points", ha="right", color=INK_SECONDARY, fontsize=8)
        ax.set_xticks(range(len(selected)))
        ax.set_xticklabels([results["solutions"][n]["label"] for n in selected], fontsize=8.5)
        ax.set_ylim(0, max(values) * 1.12)
        ax.grid(axis="x", visible=False)
        _title(ax, title)
    return fig


# ------------------------------------------------------------------ corrections
def corrections_figure(results: dict, names: list[str] | None = None, colors: dict | None = None) -> Figure:
    """Seated dB(A) of each variant: report as submitted (open marker) and corrected (filled marker)."""
    colors = colors or solution_colors(results)
    selected = _selected(results, names)
    fig, (ax,) = _new_figure(8.0, 3.6)
    for i, name in enumerate(selected):
        submitted = results["as_submitted"][name]["seated"]["dba"]
        corrected = results["solutions"][name]["seated"]["dba"]
        ax.plot([submitted, corrected], [i, i], color=AXIS, lw=LINE_WIDTH)
        ax.plot(submitted, i, marker="o", ms=9, mfc=SURFACE, mec=colors[name], mew=2, ls="none")
        ax.plot(corrected, i, marker="o", ms=9, color=colors[name], mec=SURFACE, mew=1.5, ls="none")
        ax.annotate(f"{submitted:.1f}", (submitted, i), xytext=(0, 9), textcoords="offset points", ha="center",
                    color=INK_SECONDARY, fontsize=8)
        ax.annotate(f"{corrected:.1f} ({corrected - submitted:+.1f})", (corrected, i), xytext=(0, 9),
                    textcoords="offset points", ha="center", color=INK, fontsize=8)
    ax.set_yticks(range(len(selected)))
    ax.set_yticklabels([results["solutions"][n]["label"] for n in selected])
    ax.set_ylim(-0.6, len(selected) - 0.3)
    ax.invert_yaxis()
    ax.set_xlabel("A-weighted level at the seated ear (dB(A))")
    ax.grid(axis="y", visible=False)
    _title(ax, "Report as submitted (open) and corrected (filled)")
    return fig


# ------------------------------------------------------------------ task A5: reclined passenger
def reclined_figure(results: dict) -> Figure:
    """Level change from the seated to the lying ear in every band (receiver.py), against the report's +2 dB."""
    r = results["reclined"]
    bands = np.asarray(results["bands_hz"])
    fig, (ax,) = _new_figure(8.5, 3.8)
    ax.axhline(0.0, color=AXIS, lw=1.0)
    for level, text in ((2.0, "report AS-9: +2 dB (assumed)"),
                        (r["energy_limit_db"], f"energy limit (solid angle): {r['energy_limit_db']:+.1f} dB")):
        ax.axhline(level, color=REFERENCE, lw=1.0, ls="--")
        ax.annotate(text, (1.0, level), xycoords=("axes fraction", "data"), xytext=(-4, 4), textcoords="offset points",
                    ha="right", color=INK_SECONDARY, fontsize=8)
    ax.plot(bands, r["delta_db"], color=SERIES_COLORS[0], lw=LINE_WIDTH, marker="o", ms=MARKER_SIZE, mec=SURFACE,
            mew=1.5)
    ax.axvline(r["rayleigh_up_to_hz"], color=REFERENCE, lw=0.9, ls=":")
    ax.annotate("Rayleigh integral  |  energy limit", (r["rayleigh_up_to_hz"], -2.8), ha="center", va="bottom",
                color=INK_SECONDARY, fontsize=8, bbox=dict(boxstyle="square,pad=0.2", fc=SURFACE, ec="none"))
    _band_axis(ax)
    ax.set_ylim(-3.0, 3.0)
    ax.set_ylabel("Lying minus seated (dB)")
    seated, lying = r["ear_seated_m"], r["ear_reclined_m"]
    _title(ax, f"Lying vs seated ear, finite window wall (ear {seated} -> {lying} m)")
    return fig


def all_figures(results: dict) -> dict[str, Figure]:
    """Every figure, keyed by a file-friendly name (used by the CLI --plots option)."""
    return {
        "geometry": geometry_figure(results),
        "transmission_loss": transmission_loss_figure(results),
        "spectra": spectra_figure(results),
        "nc": nc_figure(results),
        "ratings": ratings_figure(results),
        "corrections": corrections_figure(results),
        "reclined": reclined_figure(results),
    }
