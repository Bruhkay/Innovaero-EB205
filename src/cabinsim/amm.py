"""Membrane-type acoustic metamaterial (MAM) layers in the sidewall cavity, after Langfeldt (2018).

[LIT] F. Langfeldt, Membrane-type acoustic metamaterials for aircraft noise shields, Dissertation, TU Hamburg,
2018, doi:10.15480/882.1780 (sections 2.1, 3.1 and 4.2.2).

1. MAM unit cell (Langfeldt 2.1.1, 2.1.4): a rectangular membrane (edge lengths Lx, Ly, surface mass m_m,
   prestress resultant T, loss factor eta: complex prestress T (1 + j eta)), simply supported at the cell frame,
   with a rigid cylindrical mass M (diameter D) at its centre. The membrane displacement is expanded in the
   membrane eigenfunctions Phi_mn = 2 sin(m pi x / Lx) sin(n pi y / Ly) (Galerkin, Eq. 2.4-2.7); the rigid mass
   is coupled at matching points spread over its footprint, where the membrane moves with the mass. Only the
   odd-odd modes are excited by a uniform pressure acting on a centred mass. The cell's effective surface mass
   density follows from the in vacuo response to a uniform pressure difference dP (Eq. 2.71, 2.72):

       m_eff(w) = dP / (-w^2 <w>),     <w> = mean displacement over the cell (mass footprint included)

   It is independent of the angle of incidence while the cell is smaller than the wavelength (2.1.4).
   Check (tests/test_amm.py): the transmission-loss peaks of Langfeldt's measured impedance-tube cells (260 and
   400 Hz) and of his noise-shield cell (100 Hz) are reproduced within 5 %. Bending stiffness is left out
   (Langfeldt: nondimensional 1.5e-6, negligible).
2. Multi-layer wall (Langfeldt 3.1.1, Eq. 3.3-3.7): skin | blanket | air | MAM layer(s) | air | trim. Thin walls and
   MAM layers are [[1, j w m], [0, 1]] (with m = m_eff for a MAM), fluid layers the usual cos / sin matrix with
   the trace wavenumber, the blanket an equivalent fluid after Miki (1990). The transmission coefficient is
   averaged over field incidence up to 78 deg (the assumption behind the report's field-incidence TL).
3. The MAM gain is the change of this wall's TL when the MAM layers are added; it is added to the report's own
   wall TL (Sharp), so the report's double-wall model stays the reference. The cell frame is fixed to the
   fuselage frames: its mass counts in the mass budget only.
"""
from __future__ import annotations

from functools import lru_cache

import numpy as np

BAND_POINTS = 2.0 ** (np.arange(-5, 6) / 33.0)        # eleven frequencies across a 1/3-octave band
MODE_LIMIT = 79                                        # odd membrane modes m, n <= 79 (40 x 40 modes)
MATCHING_RINGS = 6                                     # matching points: centre + rings of 6, 12, ... points


# ------------------------------------------------------------------ MAM unit cell   [Langfeldt 2.1]
@lru_cache(maxsize=64)
def _cell_matrices(length_x: float, length_y: float, mass_diameter: float):
    m = np.arange(1, MODE_LIMIT + 1, 2)
    mx, ny = (a.ravel() for a in np.meshgrid(m, m, indexing="ij"))
    kx, ky = mx * np.pi / length_x, ny * np.pi / length_y
    mean_phi = 2 * (2 / (mx * np.pi)) * (2 / (ny * np.pi))                   # <Phi_mn> over the cell
    points = [(0.0, 0.0)]
    for ring in range(1, MATCHING_RINGS + 1):
        radius, count = mass_diameter / 2 * ring / MATCHING_RINGS, 6 * ring
        points += [(radius * np.cos(2 * np.pi * j / count), radius * np.sin(2 * np.pi * j / count)) for j in range(count)]
    points = np.asarray(points) + [length_x / 2, length_y / 2]
    phi_points = 2 * np.sin(np.outer(points[:, 0], kx)) * np.sin(np.outer(points[:, 1], ky))
    nr, nt = 40, 64                                                           # polar quadrature over the mass
    r = (np.arange(nr) + 0.5) / nr * mass_diameter / 2
    t = (np.arange(nt) + 0.5) / nt * 2 * np.pi
    rr, tt = np.meshgrid(r, t, indexing="ij")
    weight = (rr * (mass_diameter / 2 / nr) * (2 * np.pi / nt)).ravel()
    xq, yq = (length_x / 2 + rr * np.cos(tt)).ravel(), (length_y / 2 + rr * np.sin(tt)).ravel()
    disk_phi = (2 * np.sin(np.outer(xq, kx)) * np.sin(np.outer(yq, ky)) * weight[:, None]).sum(axis=0)
    return kx**2 + ky**2, mean_phi, phi_points, disk_phi / (length_x * length_y)


def cell_effective_mass(frequency_hz, length_x: float, length_y: float, membrane_mass: float, prestress: float,
                        loss_factor: float, added_mass: float, mass_diameter: float) -> np.ndarray:
    """Effective surface mass density m_eff(f) [kg/m^2] of a MAM unit cell (Langfeldt Eq. 2.71, 2.72)."""
    wavenumber2, mean_phi, phi_points, disk_phi = _cell_matrices(length_x, length_y, mass_diameter)
    area = length_x * length_y
    disk_share = np.pi * mass_diameter**2 / 4 / area
    count = len(phi_points)
    out = []
    for f in np.atleast_1d(np.asarray(frequency_hz, float)):
        omega2 = (2 * np.pi * f) ** 2
        inverse = 1 / (prestress * (1 + 1j * loss_factor) * wavenumber2 - omega2 * membrane_mass)
        system = np.zeros((count + 1, count + 1), complex)
        system[:count, :count] = (phi_points * inverse) @ phi_points.T / area
        system[:count, count] = -1.0                                         # membrane at the points = mass
        system[count, :count] = 1.0                                          # forces on the mass
        system[count, count] = -omega2 * added_mass
        rhs = np.zeros(count + 1, complex)
        rhs[:count] = -(phi_points * inverse) @ mean_phi                     # unit pressure difference
        try:
            solution = np.linalg.solve(system, rhs)
        except np.linalg.LinAlgError:
            solution = np.linalg.lstsq(system, rhs, rcond=None)[0]
        forces, mass_displacement = solution[:count], solution[count]
        modal = inverse * (mean_phi + phi_points.T @ forces / area)
        mean_w = mean_phi @ modal - disk_phi @ modal + disk_share * mass_displacement
        out.append(1 / (-omega2 * mean_w))
    return np.asarray(out)


@lru_cache(maxsize=256)
def _cached_effective_mass(frequencies: tuple, *cell: float) -> np.ndarray:
    return cell_effective_mass(np.asarray(frequencies), *cell)


@lru_cache(maxsize=64)
def cell_peak_frequency(length_x: float, length_y: float, membrane_mass: float, prestress: float,
                        loss_factor: float, added_mass: float, mass_diameter: float) -> float:
    """First anti-resonance (transmission-loss peak) of the cell [Hz]: the largest |m_eff| above the first
    resonance (below it the cell is stiffness-controlled and |m_eff| grows towards low frequency)."""
    args = (length_x, length_y, membrane_mass, prestress, loss_factor, added_mass, mass_diameter)
    grid = np.geomspace(20.0, 2000.0, 400)
    magnitude = np.abs(cell_effective_mass(grid, *args))
    first_resonance = int(np.argmax((magnitude[1:-1] < magnitude[:-2]) & (magnitude[1:-1] < magnitude[2:]))) + 1
    i = first_resonance + int(np.argmax(magnitude[first_resonance:]))
    fine = np.linspace(grid[max(i - 1, 0)], grid[min(i + 1, len(grid) - 1)], 81)
    return float(fine[int(np.argmax(np.abs(cell_effective_mass(fine, *args))))])


def cell_surface_mass(cell: dict) -> float:
    """Static surface mass of a MAM layer [kg/m^2]: membrane + added mass per cell + frame."""
    return cell["membrane_mass"] + cell["added_mass"] / (cell["cell_length_x"] * cell["cell_length_y"]) + cell["frame_mass"]


# ------------------------------------------------------------------ multi-layer wall   [Langfeldt 3.1]
def miki_absorber(frequency_hz, flow_resistivity: float, density: float, sound_speed: float):
    """Characteristic impedance and complex wavenumber of a fibrous absorber (equivalent fluid, e^{jwt})
    [LIT] Miki (1990), J. Acoust. Soc. Jpn. (E) 11, a corrected Delany & Bazley (1970) model."""
    f = np.asarray(frequency_hz, float)
    x = density * f / flow_resistivity
    impedance = density * sound_speed * (1 + 0.0699 * x**-0.632 - 1j * 0.107 * x**-0.632)
    wavenumber = 2 * np.pi * f / sound_speed * (1 + 0.109 * x**-0.618 - 1j * 0.160 * x**-0.618)
    return impedance, wavenumber


def _fluid_layer(impedance, wavenumber, trace_wavenumber, thickness: float):
    """Transfer matrix (p, v) of a fluid layer for a given trace wavenumber (Langfeldt Eq. 3.4)."""
    ky = np.sqrt(wavenumber**2 - trace_wavenumber**2 + 0j)
    ky = np.where(ky.imag > 0, -ky, ky)                         # decaying branch for e^{jwt}
    z = impedance * wavenumber / ky
    return np.cos(ky * thickness), 1j * z * np.sin(ky * thickness), 1j * np.sin(ky * thickness) / z, np.cos(ky * thickness)


def _product(a, b):
    return (a[0] * b[0] + a[1] * b[2], a[0] * b[1] + a[1] * b[3], a[2] * b[0] + a[3] * b[2], a[2] * b[1] + a[3] * b[3])


def wall_transmission(frequency_hz, mass_1: float, mass_2: float, gap_m: float, density: float, sound_speed: float,
                      max_incidence_deg: float, blanket_m: float = 0.0, flow_resistivity: float | None = None,
                      membranes=(), angles: int = 60) -> np.ndarray:
    """Field-incidence transmission coefficient of skin | blanket | air | MAM layers | air | trim (same air outside).

    `membranes` = [(distance from the trim [m], m_eff array of the shape of `frequency_hz`), ...].
    Limp leaves and MAM layers [[1, j w m], [0, 1]] (Langfeldt Eq. 3.6, 3.7); tau averaged over the angles with
    the weight sin(theta) cos(theta); p_t / p_i = 2 / (T11 + T12 / Z' + Z' T21 + T22) (Eq. 3.1).
    """
    f = np.asarray(frequency_hz, float)[:, None]
    theta = (np.arange(angles) + 0.5) / angles * np.radians(max_incidence_deg)
    sin_t, cos_t = np.sin(theta)[None, :], np.cos(theta)[None, :]
    omega = 2 * np.pi * f
    k0 = omega / sound_speed
    trace = k0 * sin_t
    one, zero = np.ones_like(omega * sin_t, complex), np.zeros_like(omega * sin_t, complex)
    air = density * sound_speed + 0j
    total = (one, 1j * omega * mass_1 * one, zero, one)
    blanket = min(max(blanket_m, 0.0), gap_m)
    if blanket > 0:
        impedance, wavenumber = miki_absorber(f, flow_resistivity, density, sound_speed)
        total = _product(total, _fluid_layer(impedance, wavenumber, trace, blanket))
    position = gap_m - blanket                                   # distance of the current plane from the trim
    for distance, m_eff in sorted(membranes, key=lambda item: -item[0]):
        total = _product(total, _fluid_layer(air, k0 + 0j, trace, position - distance))
        total = _product(total, (one, 1j * omega * np.asarray(m_eff)[:, None] * one, zero, one))
        position = distance
    total = _product(total, _fluid_layer(air, k0 + 0j, trace, position))
    total = _product(total, (one, 1j * omega * mass_2 * one, zero, one))
    z = density * sound_speed / cos_t
    tau = np.abs(2 / (total[0] + total[1] / z + z * total[2] + total[3])) ** 2
    weight = sin_t * cos_t
    return np.sum(tau * weight, axis=1) / np.sum(weight)


def mam_gain_db(frequencies_hz, mass_1: float, mass_2: float, cells: list[dict], gap_m: float, density: float,
                sound_speed: float, max_incidence_deg: float, blanket_m: float = 0.0,
                flow_resistivity: float | None = None) -> np.ndarray:
    """TL gain [dB] per band from adding the MAM layers `cells` to the cavity (each a dict of the layer data)."""
    free = gap_m - min(max(blanket_m, 0.0), gap_m)
    for cell in cells:
        if not 0.0 <= cell["distance_from_trim"] <= free:
            raise ValueError(f"MAM layer distance from the trim must be within the {free * 1e3:.0f} mm air gap, "
                             f"got {cell['distance_from_trim'] * 1e3:.0f} mm")
    centres = np.asarray(frequencies_hz, float)
    points = (centres[:, None] * BAND_POINTS[None, :]).ravel()
    membranes = [(cell["distance_from_trim"],
                  _cached_effective_mass(tuple(points.tolist()), cell["cell_length_x"], cell["cell_length_y"],
                                         cell["membrane_mass"], cell["prestress"], cell["loss_factor"],
                                         cell["added_mass"], cell["mass_diameter"]))
                 for cell in cells]
    args = (gap_m, density, sound_speed, max_incidence_deg, blanket_m, flow_resistivity)
    with_mam = wall_transmission(points, mass_1, mass_2, *args, membranes=membranes)
    without = wall_transmission(points, mass_1, mass_2, *args)
    shape = (len(centres), len(BAND_POINTS))
    return 10 * np.log10(without.reshape(shape).mean(axis=1) / with_mam.reshape(shape).mean(axis=1))
