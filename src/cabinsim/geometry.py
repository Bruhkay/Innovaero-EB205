"""Compartment geometry and the vector decomposition of the incident field (report 3.1, Table 4).

Coordinate system of the task (task Figure 1; see compartment.yaml):
  origin at the aft end of the window wall, on the floor;  +x forward (towards the cockpit),
  +y inboard (from the window wall y = 0 towards the aisle),  +z up.
The compartment is the box 0 <= x <= Lx, 0 <= y <= Ly, 0 <= z <= Lz.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

FACE_NAMES = {"x0": "aft end wall", "x1": "forward end wall", "y0": "window wall (outer shell)",
              "y1": "inboard wall", "z0": "floor", "z1": "ceiling"}


@dataclass(frozen=True)
class Face:
    key: str
    centre_m: np.ndarray
    normal: np.ndarray        # outward unit normal
    area_m2: float

    @property
    def name(self) -> str:
        return FACE_NAMES[self.key]


def compartment_faces(size_m: list[float]) -> list[Face]:
    """The six faces of the box, with outward normals."""
    lx, ly, lz = (float(v) for v in size_m)
    centre = np.array([lx / 2, ly / 2, lz / 2])
    faces = []
    for axis, letter in enumerate("xyz"):
        other = [lx, ly, lz]
        other.pop(axis)
        area = other[0] * other[1]
        for side in (0, 1):
            point = centre.copy()
            point[axis] = side * (lx, ly, lz)[axis]
            normal = np.zeros(3)
            normal[axis] = 1.0 if side else -1.0
            faces.append(Face(key=f"{letter}{side}", centre_m=point, normal=normal, area_m2=area))
    return faces


@dataclass(frozen=True)
class Incidence:
    """How a point source sees one face (report 3.1)."""
    face: Face
    distance_m: float           # r = |x_f - r_s|
    direction: np.ndarray       # u = (x_f - r_s) / r
    cos_theta: float            # |u . n|
    lit: bool                   # the wave arrives from outside this face (u . n_out < 0)

    @property
    def incidence_deg(self) -> float:
        return float(np.degrees(np.arccos(np.clip(self.cos_theta, 0.0, 1.0))))

    @property
    def projected_area_m2(self) -> float:
        return self.face.area_m2 * self.cos_theta


def incidence(face: Face, source_m: np.ndarray) -> Incidence:
    """r = |x_f - r_s|,  u = (x_f - r_s) / r,  cos(theta) = |u . n|   [report 3.1]"""
    offset = face.centre_m - np.asarray(source_m, float)
    distance = float(np.linalg.norm(offset))
    direction = offset / distance
    u_dot_n = float(direction @ face.normal)
    return Incidence(face=face, distance_m=distance, direction=direction, cos_theta=abs(u_dot_n), lit=u_dot_n < 0)


def decomposition(size_m: list[float], source_m: list[float], dominant_key: str) -> dict:
    """Incident field on every face the source can see, the share of the projected area of each, and how
    much the level would rise if all of them were carried instead of the dominant one only:
    delta = 10 log10( sum S cos(theta) / (S cos(theta))_dominant )   [report 3.1]
    """
    seen = [incidence(face, np.asarray(source_m, float)) for face in compartment_faces(size_m)]
    lit = [item for item in seen if item.lit]
    total = sum(item.projected_area_m2 for item in lit)
    dominant = next(item for item in seen if item.face.key == dominant_key)
    if not dominant.lit:
        raise ValueError(f"the source does not face the outer shell {dominant_key}")
    rows = [dict(face=item.face.key, name=item.face.name, direction=item.direction.round(3).tolist(),
                 distance_m=item.distance_m, incidence_deg=item.incidence_deg, area_m2=item.face.area_m2,
                 projected_area_m2=item.projected_area_m2, share=item.projected_area_m2 / total)
            for item in lit]
    return dict(size_m=[float(v) for v in size_m], faces=rows, dominant=dominant_key, distance_m=dominant.distance_m,
                incidence_deg=dominant.incidence_deg, cos_theta=dominant.cos_theta,
                all_faces_delta_db=float(10 * np.log10(total / dominant.projected_area_m2)),
                envelope_area_m2=float(sum(face.area_m2 for face in compartment_faces(size_m))),
                volume_m3=float(np.prod(size_m)))
