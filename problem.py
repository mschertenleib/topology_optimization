"""Edit this file for static compliance. OCC and point coordinates are mm, forces N."""

from dataclasses import dataclass

from netgen.occ import WorkPlane, X

from geometry import (
    box,
    disk,  # noqa: F401
    mm,
)


@dataclass(frozen=True)
class Support:
    region: object
    axes: str = "xy"  # x, y, or xy


@dataclass(frozen=True)
class Load:
    region: object
    force: tuple
    boundary: bool = (
        True  # integrate on selected exterior edges, or distribute to nodes
    )


@dataclass(frozen=True)
class Case:
    name: str
    loads: tuple
    weight: float = 1.0


# Geometry in mm. Subtract permanent holes directly from DOMAIN.
DOMAIN = (
    WorkPlane()
    .MoveTo(0, 0)
    .LineTo(7, 0)
    .LineTo(7, -40)
    .LineTo(177, -40)
    .LineTo(177, 7)
    .LineTo(57, 7, name="platform")
    .LineTo(57, 40)
    .LineTo(0, 40)
    .Close()
    .Face()
)
DOMAIN.edges.Min(X).name = "clamp"
SOLID = box(0, 0, 7, 40) + box(57, 0, 120, 7)  # None for no passive material
# DOMAIN = DOMAIN - disk(32,15,5)
# SOLID = SOLID + disk(32,15,9)  # clipped to DOMAIN

SUPPORTS = (Support("clamp"),)
CASES = (
    Case("Vertical", (Load("platform", (0.0, -100.0)),)),
    # Case("Combined",(Load("platform",(0.,-60.)),Load((120,7),(12.,0.))),weight=.5),
)
# Physical values below are SI unless explicitly marked.
THICKNESS = 10 * mm
YOUNG = 70e9
POISSON = 0.35
GRID_H = 1 * mm
TRI_H = 1.5 * mm
VOLUME = 0.30  # fraction of active area only
FILTER_RADIUS = 3 * mm  # ordinary SIMP
MIN_WALL_MM = 3.0  # full width, robust mode only
MIN_GAP_MM = 3.0
MOVE = 0.16
MAX_STEPS = 450
MIN_STEPS = 60
PATIENCE = 10
CHANGE_TOL = 0.0003  # area-weighted absolute density change
LOCAL_TOL = 0.025  # largest single-cell change
OBJECTIVE_TOL = 0.0003  # relative compliance range across the window
BETA_STAGES = ((0, 1.0), (25, 2.0), (50, 4.0), (75, 8.0), (100, 16.0))
