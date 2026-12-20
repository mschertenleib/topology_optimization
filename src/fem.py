"""Shared 2D plane stress. Coordinates in m, forces in N, moduli in Pa."""

import argparse
import os
import sys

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
from matplotlib.path import Path
from netgen.geom2d import SplineGeometry
from scipy.sparse import vstack
from scipy.spatial import cKDTree

YOUNG, NU, FLOOR = 70e9, 0.35, 1e-6
# Notebook's stepped bracket. Counterclockwise outer loop, clockwise through-holes.
OUTLINE = 0.001 * np.array(
    [(0, 0), (7, 0), (7, -40), (177, -40), (177, 7), (57, 7), (57, 40), (0, 40)]
)
HOLES = []  # e.g. [.001*np.array([(25,5),(25,15),(35,15),(35,5)])]
THICKNESS = 0.010
FORCE = (0.0, -100.0)


def fixed(x, y):
    return np.isclose(x, 0)


def loaded(x, y):
    return (x > 0.057) & np.isclose(y, 0.007)


# Exact polygons shared by cell masks and CAD reconstruction, in metres.
SOLIDS = [
    0.001 * np.array(loop)
    for loop in (
        [(0, 0), (7, 0), (7, 40), (0, 40)],
        [(57, 0), (177, 0), (177, 7), (57, 7)],
    )
]
VOIDS = []


def inside(loops, x, y):
    mask = np.zeros_like(x, bool)
    for loop in loops:
        mask |= Path(loop).contains_points(np.c_[x, y])
    return mask


def solid(x, y):
    return inside(SOLIDS, x, y)


def void(x, y):
    return inside(VOIDS, x, y)


def runtime(grid=False):
    p = argparse.ArgumentParser(description="Close the figure to stop.")
    if grid:
        group = p
        p.add_argument(
            "--levels",
            type=int,
            choices=range(1, 5),
            default=4,
            help="maximum depth with --adaptive (default 4)",
        )
        group.add_argument(
            "--adaptive",
            action="store_true",
            help="locally refine and coarsen triangles or quads",
        )
        group.add_argument(
            "--grid", action="store_true", help="square cells instead of triangles"
        )
        p.add_argument("--robust", action="store_true", help="three-field projection")
        p.add_argument("--stress", action="store_true", help="local stress constraints")
        p.add_argument(
            "--cad", action="store_true", help="reconstruct and independently analyze"
        )
        p.add_argument(
            "--shape", action="store_true", help="optimize reconstructed outline"
        )
        p.add_argument(
            "--export",
            metavar="FILE.dxf|FILE.step",
            help="export profile or extrusion in mm",
        )
    p.add_argument("--threads", type=int, default=min(4, os.cpu_count() or 1))
    args = p.parse_args()
    if grid and not args.adaptive and args.levels != 4:
        p.error("--levels requires --adaptive")
    if args.threads < 1:
        p.error("threads must be positive")
    ng.SetNumThreads(args.threads)
    return args


def mesh_for(outline, holes, h, grid, sizes=()):
    if not grid:
        geo = SplineGeometry()
        for loop in [outline, *holes]:
            ids = [geo.AppendPoint(*p) for p in loop]
            for a, b in zip(ids, ids[1:] + ids[:1]):
                geo.Append(["line", a, b], leftdomain=1, rightdomain=0)
        mp = nm.MeshingParameters(maxh=h)
        for x, y, size in sizes:
            mp.RestrictH(x, y, 0.0, size)
        return ng.Mesh(geo.GenerateMesh(mp=mp))
    # Include whole squares by center, omit unused vertices (no singular ghost DOFs).
    nx, ny = np.ceil(np.ptp(outline, axis=0) / h - 1e-10).astype(int)
    j, i = np.indices((ny + 1, nx + 1))
    xy = outline.min(0) + h * np.c_[i.ravel(), j.ravel()]
    first = (j[:-1, :-1] * (nx + 1) + i[:-1, :-1]).ravel()
    centers = xy[first] + h / 2
    keep = Path(outline).contains_points(centers)
    for loop in holes:
        keep &= ~Path(loop).contains_points(centers)
    cells = first[keep, None] + [0, 1, nx + 2, nx + 1]
    return quads(xy, cells)


def quads(xy, cells):
    m = nm.Mesh(dim=2)
    region = m.AddRegion("body", dim=2)
    ids = {k: m.Add(nm.MeshPoint(nm.Pnt(*xy[k], 0))) for k in np.unique(cells)}
    for row in cells:
        m.Add(nm.Element2D(region, [ids[k] for k in row]))
    return ng.Mesh(m)


def array(v):
    return v.FV().NumPy()


class Body:
    """Linear P1 or bilinear Q1 displacements, one modulus per cell."""

    def __init__(
        self,
        mesh,
        thickness,
        clamp,
        force_region=None,
        force=None,
        hanging=False,
    ):
        self.mesh = mesh
        self.xy = np.array([v.point for v in mesh.vertices])
        self.cells = np.array([[v.nr for v in e.vertices] for e in mesh.Elements()])
        points = self.xy[self.cells]
        self.center = points.mean(1)
        self.area = ng.Integrate(1, mesh, element_wise=True).NumPy().copy()
        edges = np.stack(
            [self.cells, np.roll(self.cells, -1, axis=1)], axis=-1
        ).reshape(-1, 2)
        edges, count = np.unique(np.sort(edges, axis=1), axis=0, return_counts=True)
        boundary = edges[count == 1]
        self.P = None
        if hanging:
            boundary = self.constrain(boundary)
        mids = self.xy[boundary].mean(1)

        def select(fn):
            result = boundary[fn(*mids.T)]
            if not len(result):
                raise ValueError(
                    f"Empty boundary: {fn.__name__}. Check h and edge midpoints."
                )
            return result

        self.boundary = boundary
        V = ng.VectorH1(mesh, order=1)
        self.free = ng.BitArray(V.ndof)
        self.free.Set()
        if self.P is not None:
            self.lock(self.hanging[:, 0])
        self.u, self.z = ng.GridFunction(V), ng.GridFunction(V)
        self.f = self.u.vec.CreateVector()
        self.f[:] = 0
        self.markers = []
        self.mechanism = force_region is None
        if not self.mechanism:
            self.fixed = select(clamp)
            self.loaded = select(force_region)
            self.force = np.asarray(force, float)
            self.lock(np.unique(self.fixed))
            a, b = self.loaded.T
            lengths = np.linalg.norm(self.xy[a] - self.xy[b], axis=1)
            w = np.bincount(
                self.loaded.ravel(), np.repeat(lengths, 2), minlength=mesh.nv
            ) / (2 * lengths.sum())
            array(self.f)[:] = (self.force[:, None] * w).ravel()
            self.markers = [
                (self.fixed, None, "#159186"),
                (self.loaded, self.force, "#e75631"),
            ]
        self.mod = ng.GridFunction(ng.L2(mesh, order=0))

        def energy(u, v):
            e, g = ng.Sym(ng.Grad(u)), ng.Sym(ng.Grad(v))
            return (
                thickness
                * YOUNG
                * (
                    ng.InnerProduct(e, g) / (1 + NU)
                    + NU / (1 - NU**2) * ng.Trace(e) * ng.Trace(g)
                )
            )

        u, v = V.TnT()
        self.a = ng.BilinearForm(V, symmetric=True, symmetric_storage=self.P is None)
        self.a += (self.mod * energy(u, v)).Compile() * ng.dx
        self.integrand = energy(self.u, self.z if self.mechanism else self.u).Compile()
        self.mixed = energy(self.u, self.z).Compile()
        self.inv = None

    def constrain(self, boundary):
        # A coarse edge and its two halves each occur once. Remove all three
        # from the physical boundary and tie the midpoint to the end nodes.
        mid = self.xy[boundary].mean(axis=1)
        dist, ids = cKDTree(self.xy).query(mid)
        unmatched = set(map(tuple, boundary))
        triples = []
        for (a, b), m in zip(boundary[dist < 1e-12], ids[dist < 1e-12]):
            halves = [tuple(sorted((a, m))), tuple(sorted((m, b)))]
            if not all(edge in unmatched for edge in halves):
                continue
            triples.append((m, a, b))
            unmatched.difference_update([(a, b), *halves])
        self.hanging = np.array(triples, dtype=int).reshape(-1, 3)
        if triples:
            n = self.mesh.nv
            m, a, b = self.hanging.T
            if np.intersect1d(m, np.r_[a, b]).size:
                raise ValueError("Nested hanging nodes")
            keep = np.setdiff1d(np.arange(n), m)
            rows, cols = np.r_[keep, m, m], np.r_[keep, a, b]
            vals = np.r_[np.ones(len(keep)), np.full(2 * len(m), 0.5)]
            self.P = ng.la.SparseMatrixd.CreateFromCOO(
                np.r_[rows, rows + n].astype(np.int32),
                np.r_[cols, cols + n].astype(np.int32),
                np.tile(vals, 2),
                2 * n,
                2 * n,
            )
        return np.asarray(sorted(unmatched))

    def lock(self, nodes):
        for i in nodes:
            self.free[int(i)] = self.free[int(i + self.mesh.nv)] = False

    def factor(self, rho, p):
        array(self.mod.vec)[:] = FLOOR + (1 - FLOOR) * rho**p
        self.a.Assemble()
        K = self.a.mat
        if self.P is not None:
            # Both the primal and adjoint use P (P^T K P)^-1 P^T.
            P = self.P
            reduced = (P.T @ K @ P).CreateSparseMatrix()
            if self.inv is None:
                self.reduced = reduced
                self.chol = reduced.Inverse(self.free, inverse="sparsecholesky")
                self.inv = P @ self.chol @ P.T
            else:
                self.reduced.AsVector().data = reduced.AsVector()
                self.chol.Update()
            return K
        # A refined mesh can cause NGSolve to replace the matrix on reassembly.
        address = array(K.AsVector()).ctypes.data
        if self.inv is None or address != self.address:
            self.address = address
            self.inv = K.Inverse(self.free, inverse="sparsecholesky")
        else:
            self.inv.Update()
        return K

    def solve(self, rho, p):
        self.factor(rho, p)
        self.u.vec.data = self.inv * self.f
        return ng.InnerProduct(self.f, self.u.vec), self.gradient(rho, p)

    def gradient(self, rho, p):
        energy = ng.Integrate(
            self.integrand, self.mesh, element_wise=True, order=2
        ).NumPy()
        return -p * (1 - FLOOR) * rho ** (p - 1) * energy


def bracket(h, grid, sizes=()):
    return Body(
        mesh_for(OUTLINE, HOLES, h, grid, sizes), THICKNESS, fixed, loaded, FORCE
    )


def masks(body, fill, empty):
    s = fill(*body.center.T)
    v = empty(*body.center.T)
    if np.any(s & v):
        raise ValueError("Overlapping solid and void")
    return s, ~(s | v)


def cone(body, radius):
    # Area-weighted density filter. Backpropagate with H.T on graded meshes.
    tree = cKDTree(body.center)
    # Build row blocks so that the finest level does not require a full
    # COO distance matrix and several copies of the normalized filter.
    blocks = []
    for start in range(0, len(body.area), 1024):
        centers = body.center[start : start + 1024]
        block = (
            cKDTree(centers)
            .sparse_distance_matrix(tree, radius, output_type="coo_matrix")
            .tocsr()
        )
        block.data = (radius - block.data) * body.area[block.indices]
        block.data /= np.repeat(
            np.asarray(block.sum(axis=1)).ravel(), np.diff(block.indptr)
        )
        blocks.append(block)
    return vstack(blocks, format="csr")


class View:
    def __init__(self, title, ylabel):
        import matplotlib.pyplot as plt

        self.plt = plt
        self.fig, (self.ax, self.graph) = plt.subplots(
            1,
            2,
            figsize=(11, 4.7),
            gridspec_kw={"width_ratios": [2, 1]},
            layout="constrained",
        )
        self.fig.canvas.manager.set_window_title(title)
        self.graph.set(xlabel="Evaluation", ylabel=ylabel)
        self.graph.grid(alpha=0.2)
        (self.line,) = self.graph.plot([], [], color="#10796f")
        self.history = []
        self.body = None
        plt.show(block=False)

    def setup(self, b, s, active):
        from matplotlib.collections import LineCollection, PolyCollection

        self.body = b
        ax = self.ax
        ax.clear()
        ax.set(aspect="equal", xlabel="x [mm]", ylabel="y [mm]")
        xy = b.xy * 1000
        polygons = xy[b.cells]
        self.field = PolyCollection(
            polygons, cmap="Greys", clim=(0, 1), edgecolors="none", antialiased=False
        )
        ax.add_collection(self.field)
        self.overlays = []
        self.ports = []
        for mask, c in [(s, "#406288"), (~active & ~s, "#f5d6a3")]:
            if mask.any():
                layer = PolyCollection(polygons[mask], facecolors=c, edgecolors="none")
                ax.add_collection(layer)
                self.overlays.append((layer, b.cells[mask]))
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

    def update(self, b, s, active, rho, value, volume, last=False):
        self.history.append(value)
        k = len(self.history)
        if not self.plt.fignum_exists(self.fig.number):
            raise SystemExit
        if not last and k % 3 and b is self.body:
            return
        if b is not self.body:
            self.setup(b, s, active)
        self.field.set_array(rho)
        self.ax.set_title(
            f"{b.mesh.ne:,} cells   ·   volume {volume:.1%}   ·   step {k}"
        )
        self.line.set_data(np.arange(1, k + 1), self.history)
        self.graph.relim()
        self.graph.autoscale_view()
        self.graph.set_title(f"{value:.5g}")
        self.fig.canvas.draw_idle()
        self.fig.canvas.flush_events()

    def finish(self):
        self.plt.show(block=True)
