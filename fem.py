"""Shared 2D plane stress. Coordinates in m, forces in N, moduli in Pa."""

import argparse
import os
import sys
from time import monotonic

# Prefer Tk on a Linux desktop to avoid Qt/xcb plugin conflicts.
if (
    sys.platform.startswith("linux")
    and os.environ.get("DISPLAY")
    and not os.environ.get("MPLBACKEND")
):
    try:
        import tkinter as _tk  # noqa: F401
    except ImportError:
        pass
    else:
        os.environ["MPLBACKEND"] = "TkAgg"

import netgen.meshing as nm
import ngsolve as ng
import numpy as np
from scipy.spatial import Delaunay, cKDTree

YOUNG, NU, FLOOR = 70e9, 0.35, 1e-6


def core_count():
    try:
        return len(os.sched_getaffinity(0))
    except AttributeError:
        return os.cpu_count() or 1


def runtime(mechanism=False):
    p = argparse.ArgumentParser(description="Close the figure to stop.")
    mesh = p.add_mutually_exclusive_group()
    mesh.add_argument(
        "--grid",
        dest="grid",
        action="store_true",
        help="boundary-fitted quad/triangle grid",
    )
    mesh.add_argument(
        "--triangles",
        dest="grid",
        action="store_false",
        help="unstructured triangle mesh",
    )
    p.set_defaults(grid=mechanism)
    p.add_argument("--robust", action="store_true", help="three-field projection")
    p.add_argument("--threads", type=int, default=core_count())
    args = p.parse_args()
    if args.threads < 1:
        p.error("threads must be positive")
    ng.SetNumThreads(args.threads)
    return args


def combine(xy, t, h, origin, segments):
    # Merge only pairs covering one exact grid square, with no constrained diagonal.
    r = (xy - origin) / h
    lattice = np.max(abs(r - np.rint(r)), axis=1) < 1e-6
    tgrid = np.rint(r[t]).astype(int)
    good = np.all(lattice[t], axis=1) & np.all(np.ptp(tgrid, axis=1) == 1, axis=1)
    keys = tgrid[good].min(1)
    _, _, inv, count = np.unique(
        keys, axis=0, return_index=True, return_inverse=True, return_counts=True
    )
    inv = inv.ravel()
    sort = np.flatnonzero(good)[np.argsort(inv)]
    start = np.cumsum(count) - count
    k = start[count == 2]
    pairs = np.c_[sort[k], sort[k + 1]]
    protected = {tuple(sorted(edge)) for edge in segments}
    skip = np.zeros(len(t), bool)
    quads = []
    for i, j in pairs:
        diag = set(t[i]).intersection(t[j])
        if len(diag) != 2 or tuple(sorted(diag)) in protected:
            continue
        nodes = list(set(t[i]).union(t[j]))
        if len(nodes) != 4:
            continue
        pts = xy[nodes]
        a = pts - pts.mean(0)
        quads.append(np.asarray(nodes)[np.argsort(np.arctan2(a[:, 1], a[:, 0]))])
        skip[[i, j]] = True
    return quads + list(t[~skip])


def grid_mesh(source, h, pts=()):
    """Recover Netgen's boundary chords and material interfaces on a lattice."""
    from matplotlib.tri import Triangulation

    coords = np.array([v.point for v in source.vertices])
    tris = np.array([[v.nr for v in e.vertices] for e in source.Elements()])
    finder = Triangulation(*coords.T, triangles=tris).get_trifinder()
    fixed = np.array([[v.nr for v in e.vertices] for e in source.Elements(ng.BND)])
    labels = np.array([e.mat for e in source.Elements(ng.BND)])
    pts = np.asarray(pts).reshape(-1, 2)
    ids = np.unique(np.r_[fixed.ravel(), cKDTree(coords).query(pts)[1]])
    xy = coords[ids]
    edges = np.searchsorted(ids, fixed)
    origin = coords.min(0)
    nx, ny = np.ceil(np.ptp(coords, axis=0) / h).astype(int)
    j, i = np.indices((ny + 1, nx + 1))
    grid = origin + h * np.c_[i.ravel(), j.ravel()]
    grid = grid[(finder(*grid.T) >= 0) & (cKDTree(xy).query(grid)[0] > 0.42 * h)]
    # Avoid near-collinear extra vertices along boundary chords.
    for f in (0.25, 0.5, 0.75):
        samples = xy[edges[:, 0]] * (1 - f) + xy[edges[:, 1]] * f
        grid = grid[cKDTree(samples).query(grid)[0] > 0.30 * h]
    xy = np.vstack([xy, grid])
    for _ in range(12):
        t = Delaunay(xy).simplices

        size = len(xy)

        def codes(a, n=size):
            return np.sort(a, axis=-1).astype(np.int64) @ np.array([n, 1])

        missing = ~np.isin(
            codes(edges), codes(np.stack([t, np.roll(t, 1, axis=1)], axis=-1))
        )
        if not missing.any():
            break
        a, b = edges[missing].T
        mid = (xy[a] + xy[b]) / 2
        d, idx = cKDTree(xy).query(mid)
        add = d > 1e-7
        idx[add] = len(xy) + np.arange(add.sum())
        xy = np.vstack([xy, mid[add]])
        edges = np.vstack([edges[~missing], np.c_[a, idx], np.c_[idx, b]])
        labels = np.r_[labels[~missing], labels[missing], labels[missing]]
    else:
        raise ValueError("Boundary recovery failed. Reduce GRID_H or use triangles.")
    t = t[finder(*xy[t].mean(1).T) >= 0]
    cells = combine(xy, t, h, origin, edges)
    used = np.unique(np.concatenate(cells))
    mesh = elements(xy, cells)
    return mesh, finder, np.searchsorted(used, edges), labels


def elements(xy, cells):
    m = nm.Mesh(dim=2)
    region = m.AddRegion("body", dim=2)
    ids = {
        k: m.Add(nm.MeshPoint(nm.Pnt(*xy[k], 0)))
        for k in np.unique(np.concatenate(cells))
    }
    for row in cells:
        m.Add(nm.Element2D(region, [ids[k] for k in row]))
    return ng.Mesh(m)


def array(v):
    return v.FV().NumPy()


class Body:
    """Linear P1 or bilinear Q1 displacements, one modulus per cell."""

    def __init__(self, mesh, thickness, young=YOUNG, nu=NU, unit=1.0):
        self.mesh = mesh
        self.xy = np.array([v.point for v in mesh.vertices]) * unit
        rows = [[v.nr for v in e.vertices] for e in mesh.Elements()]
        mixed = len(set(map(len, rows))) > 1
        self.cells = rows if mixed else np.asarray(rows)
        self.polygons = [self.xy[row] for row in rows] if mixed else self.xy[self.cells]
        self.center = (
            np.array([p.mean(0) for p in self.polygons])
            if mixed
            else self.polygons.mean(1)
        )
        self.area = (
            ng.Integrate(1, mesh, element_wise=True, order=4).NumPy().copy() * unit**2
        )
        edge_groups = []
        owners = []
        for n in (3, 4):
            c = np.array([r for r in rows if len(r) == n])
            if len(c):
                owners.append(
                    np.repeat([i for i, r in enumerate(rows) if len(r) == n], n)
                )
                edge_groups.append(
                    np.stack((c, np.roll(c, -1, axis=1)), axis=-1).reshape(-1, 2)
                )
        edges, first, inv, count = np.unique(
            np.sort(np.vstack(edge_groups), axis=1),
            axis=0,
            return_index=True,
            return_inverse=True,
            return_counts=True,
        )
        owner = np.concatenate(owners)
        other = np.full(len(edges), len(rows))
        keep = np.ones(len(owner), bool)
        keep[first] = False
        other[inv.ravel()[keep]] = owner[keep]
        self.incidence = edges, owner[first], other
        self.boundary = edges[count == 1]
        V = ng.VectorH1(mesh, order=1)
        self.nd = V.ndof // 2
        self.free = ng.BitArray(V.ndof)
        self.free.Set()
        self.u, self.z = ng.GridFunction(V), ng.GridFunction(V)
        self.markers = []
        self.node_markers = []
        self.mod = ng.GridFunction(ng.L2(mesh, order=0))

        # Under a uniform 2D coordinate scaling the two gradient factors
        # cancel the area Jacobian. Displacements and forces remain SI.
        def energy(u, v):
            e, g = ng.Sym(ng.Grad(u)), ng.Sym(ng.Grad(v))
            return (
                thickness
                * young
                * (
                    ng.InnerProduct(e, g) / (1 + nu)
                    + nu / (1 - nu**2) * ng.Trace(e) * ng.Trace(g)
                )
            )

        u, v = V.TnT()
        self.a = ng.BilinearForm(V, symmetric=True, symmetric_storage=True)
        self.a += (self.mod * energy(u, v)).Compile() * ng.dx
        self.integrand = energy(self.u, self.z).Compile()
        self.strain_energy = energy(self.u, self.u).Compile()
        self.inv = None

    def lock(self, nodes):
        for i in nodes:
            self.free[int(i)] = self.free[int(i + self.mesh.nv)] = False

    def factor(self, rho, p):
        array(self.mod.vec)[:] = FLOOR + (1 - FLOOR) * rho**p
        self.a.Assemble()
        K = self.a.mat
        # Reuse the symbolic factorization while NGSolve retains the matrix.
        address = array(K.AsVector()).ctypes.data
        if self.inv is None or address != self.address:
            self.address = address
            self.inv = K.Inverse(self.free, inverse="sparsecholesky")
        else:
            self.inv.Update()
        return K

    def gradient(self, rho, p):
        energy = ng.Integrate(
            self.integrand, self.mesh, element_wise=True, order=2
        ).NumPy()
        return -p * (1 - FLOOR) * rho ** (p - 1) * energy


class View:
    def __init__(self, title, ylabel, *, mechanism=False):
        import matplotlib.pyplot as plt

        self.plt = plt
        # Fixed margins keep changing tick labels from moving either panel.
        self.fig = plt.figure(figsize=(12, 6) if mechanism else (11, 4.7), layout="none")
        self.fig.canvas.manager.set_window_title(title)
        grid = self.fig.add_gridspec(
            1, 2, width_ratios=[1.45 if mechanism else 2, 1],
            left=0.075, right=0.965, bottom=0.14, top=0.91, wspace=0.30,
        )
        self.ax = self.fig.add_subplot(grid[0])
        if mechanism:
            right = grid[1].subgridspec(2, 1, height_ratios=[3, 2], hspace=0.52)
            self.graph = self.fig.add_subplot(right[0])
            self.graph.set_xlabel("Accepted update")
            self.info = self.fig.add_subplot(right[1])
            self.info.axis("off")
        else:
            self.graph = self.fig.add_subplot(grid[1])
            self.graph.set_xlabel("Evaluation")
        self.graph.set_ylabel(ylabel)
        self.graph.grid(alpha=0.2)
        (self.line,) = self.graph.plot([], [], color="#10796f")
        self.history = []
        self.body = None
        plt.show(block=False)

    def setup(self, b):
        from matplotlib.collections import LineCollection, PolyCollection

        self.body = b
        ax = self.ax
        ax.clear()
        ax.set(aspect="equal", xlabel="x [mm]", ylabel="y [mm]")
        xy = b.xy * 1000
        polygons = (
            [p * 1000 for p in b.polygons] if isinstance(b.cells, list) else xy[b.cells]
        )
        self.field = PolyCollection(
            polygons, cmap="Greys", clim=(0, 1), edgecolors="none", antialiased=False
        )
        ax.add_collection(self.field)
        self.ports = []
        for nodes, color, marker in b.node_markers:
            ax.scatter(*xy[nodes].T, c=color, s=12, marker=marker, zorder=5)
        for edges, d, c in b.markers:
            lines = xy[edges]
            line = LineCollection(lines, colors=c, linewidths=3)
            ax.add_collection(line)
            arrow = delta = None
            if d is not None:
                center = lines.mean(axis=(0, 1))
                delta = d / np.linalg.norm(d) * np.ptp(xy, axis=0).max() * 0.09
                arrow = ax.annotate(
                    "",
                    center,
                    center - delta,
                    arrowprops={"arrowstyle": "-|>", "color": c, "lw": 2},
                )
            self.ports.append((line, edges, arrow, delta))
        ax.margins(0.14)
        ax.autoscale_view()

    def update(self, b, rho, value, volume, last=False, step=None):
        if step is not None and last and self.history:
            self.history[-1] = value
        else:
            self.history.append(value)
        k = len(self.history) if step is None else step
        if not self.plt.fignum_exists(self.fig.number):
            raise SystemExit
        now = monotonic()
        if not last and b is self.body and now - self.last_draw < 0.12:
            return
        self.last_draw = now
        if b is not self.body:
            self.setup(b)
        self.field.set_array(rho)
        self.ax.set_title(
            f"{b.mesh.ne:,} cells   ·   volume {volume:.1%}   ·   step {k}"
        )
        self.line.set_data(np.arange(k + 1 - len(self.history), k + 1), self.history)
        self.graph.relim()
        self.graph.autoscale_view()
        self.graph.set_title(f"{value:.5g}")
        self.fig.canvas.draw_idle()
        self.fig.canvas.flush_events()

    def finish(self):
        self.plt.show(block=True)
