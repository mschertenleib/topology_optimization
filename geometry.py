"""OCC construction and FEM attachments. Geometry in mm, body data in SI."""

import ngsolve as ng
import numpy as np
from netgen import occ

import fem

mm = 1e-3


def box(x, y, w, h):
    return occ.WorkPlane().MoveTo(x, y).Rectangle(w, h).Face()


def disk(x, y, r):
    return occ.WorkPlane().Circle(x, y, r).Face()


def points(region):
    if callable(region) or isinstance(region, str):
        return np.empty((0, 2))
    return np.asarray(region, float).reshape(-1, 2)


def body(
    domain, solid, h, grid, thickness, young=fem.YOUNG, nu=fem.NU, selectors=(), pads=()
):
    """Partition geometry before meshing. Holes have neither nodes nor stiffness."""
    face = domain
    parts = []
    for i, pad in enumerate(pads):
        region = domain * pad
        if not len(region.faces) or (region - face).mass > 1e-8:
            raise ValueError("Empty or overlapping rigid pads")
        region.faces.name = f"pad{i}"
        parts.append(region)
        face = face - region
    if solid is not None:
        keep = face * solid
        if len(keep.faces):
            keep.faces.name = "solid"
            parts.append(keep)
            face = face - keep
    if not len(face.faces):
        raise ValueError("No designable area")
    face.faces.name = "design"
    parts.insert(0, face)
    pts = (
        np.unique(np.vstack([points(r) for r in selectors]), axis=0)
        if selectors
        else np.empty((0, 2))
    )
    for x, y in pts:
        v = occ.Vertex(occ.Pnt(x, y, 0))
        if domain.Distance(v) > 1e-6:
            raise ValueError(f"Missing attachment at {(x, y)} mm")
        if not any(u.Distance(v) < 1e-6 for part in parts for u in part.vertices):
            parts.append(v)
    model = occ.Glue(parts) if len(parts) > 1 else face
    src = ng.Mesh(occ.OCCGeometry(model, dim=2).GenerateMesh(maxh=h / mm))
    tags = np.array([e.mat for e in src.Elements()])
    if grid:
        mesh, finder, edges, labels = fem.grid_mesh(src, h / mm, pts)
    else:
        mesh = src
        edges = np.array([[v.nr for v in e.vertices] for e in mesh.Elements(ng.BND)])
        labels = np.array([e.mat for e in mesh.Elements(ng.BND)])
    b = fem.Body(mesh, thickness, young, nu, unit=mm)
    if len(np.unique(np.concatenate(b.cells))) != mesh.nv:
        raise ValueError("Unused vertices in mesh. Check point and curve coincidences.")
    b.segments, b.labels = edges, labels
    b.tags = tags[finder(*(b.center / mm).T)] if grid else tags
    b.solid = b.tags != "design"
    if grid and not np.isclose(
        b.area.sum(), ng.Integrate(1, src) * mm**2, rtol=1e-7, atol=1e-13
    ):
        raise ValueError("Grid area mismatch")
    return b
