"""
Outputs: structure.vol and density.npy (physical density in volume-element order).
Without a GUI backend the final figure is saved to topopt.png. All quantities are SI.
Orange marks the clamp, blue the load. VOLUME applies only to the active faces.
Filter background: doi:10.1016/j.cma.2025.118712. OC update inspired by top99neo.
"""

from __future__ import annotations

import argparse
import os
import sys
from time import perf_counter
from typing import TYPE_CHECKING

import ngsolve as ng
import numpy as np
from netgen.occ import Glue, MoveTo, OCCGeometry, Rectangle, X, Y
from numpy.typing import NDArray
from scipy.optimize import brentq
from scipy.sparse import csr_matrix, diags
from scipy.sparse.linalg import SuperLU, splu

if TYPE_CHECKING:
    from matplotlib.axes import Axes
    from matplotlib.collections import PolyCollection
    from matplotlib.figure import Figure
    from matplotlib.lines import Line2D

Field = NDArray[np.float64]
Indices = NDArray[np.int64]

MAXH, FILTER_RADIUS = 0.001, 0.0005
YOUNG, POISSON, THICKNESS = 70e9, 0.35, 0.01
FORCE = (0.0, -100.0)  # total force in N, distributed uniformly over "force"
VOLUME, PENALTY, MOVE = 0.30, 3.0, 0.20
MIN_MODULUS = 1e-9  # relative to solid
STEPS, TOLERANCE = 50, 0.001
THREADS = min(4, os.cpu_count() or 1)


def bracket() -> ng.Mesh:
    """Edit the OCC faces here. Subtract holes from active to impose true voids."""
    support = Rectangle(0.007, 0.04).Face()
    active = (
        MoveTo(0.007, -0.04).Rectangle(0.05, 0.08).Face()
        + MoveTo(0.057, -0.04).Rectangle(0.12, 0.04).Face()
    )
    platform = MoveTo(0.057, 0).Rectangle(0.12, 0.007).Face()
    # Example cutout: active = active - MoveTo(0.02, 0).Rectangle(0.005, 0.005).Face()
    # For another solid pad, subtract its face, name it "passive" and include it in Glue.
    active.faces.name = "active"
    support.faces.name = platform.faces.name = "passive"
    support.edges.Min(X).name = "fix"
    platform.edges.Max(Y).name = "force"
    geometry = OCCGeometry(Glue([support, active, platform]), dim=2)
    return ng.Mesh(geometry.GenerateMesh(maxh=MAXH))


class HelmholtzFilter:
    """Cell averages P, lumped mass M and diffusion L. Factor M + r²L once."""

    average: csr_matrix
    factor: SuperLU
    area: Field

    def __init__(self, mesh: ng.Mesh, triangles: Indices, area: Field) -> None:
        self.area = area
        rows = np.repeat(np.arange(len(area)), 3)
        self.average = csr_matrix(
            (np.full(rows.size, 1 / 3), (rows, triangles.ravel())), shape=(len(area), mesh.nv)
        )
        mass = self.average.T @ area
        # P1 vertex DOFs follow Netgen vertex numbering. Restrict diffusion to active faces.
        space = ng.H1(mesh, order=1)
        u, v = space.TnT()
        laplace = ng.BilinearForm(ng.grad(u) * ng.grad(v) * ng.dx("active")).Assemble()
        diffusion = csr_matrix(
            tuple(np.asarray(a) for a in laplace.mat.CSR()), shape=(mesh.nv, mesh.nv), copy=True
        )
        # Remove negative edge conductances on obtuse meshes and restore zero row sums.
        np.minimum(diffusion.data, 0.0, out=diffusion.data)
        diffusion.setdiag(-np.asarray(diffusion.sum(axis=1)).ravel())
        diffusion.eliminate_zeros()
        mass[mass == 0] = 1.0  # identity on unused passive vertices
        self.factor = splu(
            (diags(mass) + FILTER_RADIUS**2 * diffusion).tocsc(), permc_spec="MMD_AT_PLUS_A"
        )

    def apply(self, values: Field) -> Field:
        # Self-adjoint under the area-weighted inner product; also preserves volume.
        rhs = self.average.T @ (self.area * values)
        return self.average @ self.factor.solve(rhs)


class Elasticity:
    stiffness: ng.BilinearForm
    load: ng.LinearForm
    displacement: ng.GridFunction
    modulus: Field
    energy: ng.CoefficientFunction
    inverse: ng.BaseMatrix | None = None

    def __init__(self, mesh: ng.Mesh) -> None:
        modulus = ng.GridFunction(ng.L2(mesh, order=0))
        self.modulus = modulus.vec.FV().NumPy()
        space = ng.VectorH1(mesh, order=2, dirichlet="fix")
        self.displacement = ng.GridFunction(space)
        u, v = space.TnT()

        def work(a: ng.CoefficientFunction, b: ng.CoefficientFunction) -> ng.CoefficientFunction:
            strain = ng.Sym(ng.Grad(a))
            stress = (strain + POISSON / (1 - POISSON) * ng.Trace(strain) * ng.Id(2)) / (
                1 + POISSON
            )
            return THICKNESS * YOUNG * ng.InnerProduct(stress, ng.Sym(ng.Grad(b)))

        self.stiffness = ng.BilinearForm(space, symmetric=True, symmetric_storage=True)
        self.stiffness += (modulus * work(u, v)).Compile() * ng.dx
        self.energy = work(self.displacement, self.displacement).Compile()
        length = ng.Integrate(ng.CF(1) * ng.ds("force"), mesh)
        if length <= 0 or not space.GetDofs(mesh.Boundaries("fix")).NumSet():
            raise ValueError("Name the support and load edges 'fix' and 'force'.")
        self.load = ng.LinearForm(ng.CF(FORCE) * v / length * ng.ds("force")).Assemble()

    def solve(self, density: Field) -> tuple[float, Field]:
        self.modulus[:] = MIN_MODULUS + (1 - MIN_MODULUS) * density**PENALTY
        self.stiffness.Assemble()
        space = self.displacement.space
        if self.inverse is None:
            self.inverse = self.stiffness.mat.Inverse(space.FreeDofs(), inverse="sparsecholesky")
        else:
            self.inverse.Update()
        self.displacement.vec.data = self.inverse * self.load.vec
        compliance = ng.InnerProduct(self.load.vec, self.displacement.vec)
        # On straight P2 triangles the strain product is quadratic.
        energy = ng.Integrate(self.energy, space.mesh, order=2, element_wise=True).NumPy()
        benefit = PENALTY * (1 - MIN_MODULUS) * density ** (PENALTY - 1) * energy
        return float(compliance), benefit  # -dC/d(physical density), integrated per cell


def oc_update(design: Field, benefit: Field, area: Field) -> Field:
    """Move-limited optimality criteria with a scalar volume constraint."""
    lower = np.maximum(0.0, design - MOVE)
    upper = np.minimum(1.0, design + MOVE)
    direction = design * np.sqrt(np.maximum(benefit, 0.0))
    direction = np.maximum(direction / max(direction.max(), 1e-30), 1e-15)
    target = VOLUME * area.sum()

    def residual(scale: float) -> float:
        return float(np.sum(area * np.clip(scale * direction, lower, upper)) - target)

    high = 1.0
    while residual(high) < 0:
        high *= 2
    scale = brentq(residual, 0.0, high, rtol=1e-9)
    return np.clip(scale * direction, lower, upper)


class Display:
    history: list[float]
    enabled: bool
    interactive: bool = False
    figure: Figure
    design: Axes
    chart: Axes
    image: PolyCollection
    curve: Line2D

    def __init__(self, enabled: bool, mesh: ng.Mesh, triangles: Indices) -> None:
        self.enabled = enabled
        self.history = []
        if not enabled:
            return

        import matplotlib
        import matplotlib.pyplot as plt
        from matplotlib.collections import LineCollection
        from matplotlib.colors import LinearSegmentedColormap

        # Respect an explicit backend. Prefer Tk on Windows/Linux and Cocoa on macOS.
        if not os.environ.get("MPLBACKEND"):
            try:
                plt.switch_backend("MacOSX" if sys.platform == "darwin" else "TkAgg")
            except ImportError:
                plt.switch_backend("Agg")
        self.figure, (self.design, self.chart) = plt.subplots(
            2, 1, figsize=(10, 7), height_ratios=(2.3, 1), num="Topology optimization"
        )
        self.figure.subplots_adjust(left=0.10, right=0.96, top=0.92, bottom=0.09, hspace=0.18)
        self.design.set_axis_off()
        colors = LinearSegmentedColormap.from_list("material", ["white", "#244459"])
        self.design.set_aspect("equal")
        points = np.array([vertex.point for vertex in mesh.vertices])
        x, y = points.T
        self.image = self.design.tripcolor(
            x,
            y,
            triangles,
            facecolors=np.zeros(mesh.ne),
            cmap=colors,
            vmin=0,
            vmax=1,
            edgecolors="none",
        )
        for name, color in [("fix", "#cd5a25"), ("force", "#3169bd")]:
            edges = [[v.nr for v in e.vertices] for e in mesh.Elements(ng.BND) if e.mat == name]
            self.design.add_collection(LineCollection(points[edges], colors=color, linewidths=3))
        self.chart.set(xlabel="Iteration", ylabel="Compliance [N·m]")
        self.chart.grid(alpha=0.22)
        self.chart.spines[["right", "top"]].set_visible(False)
        (self.curve,) = self.chart.plot([], [], color="#087a86", lw=1.8)
        self.interactive = matplotlib.get_backend().lower() != "agg"
        if not self.interactive:
            print("No interactive display. Saving the final plot to topopt.png.")
        else:
            plt.show(block=False)

    def update(self, density: Field, compliance: float, volume: float) -> None:
        self.history.append(compliance)
        if not self.enabled:
            return
        import matplotlib.pyplot as plt

        if not plt.fignum_exists(self.figure.number):
            raise SystemExit
        step = len(self.history)
        self.image.set_array(density)
        self.design.set_title(
            f"SIMP   ·   iteration {step}   ·   C = {compliance:.5g} N·m"
            f"   ·   active volume {volume:.2%}",
            pad=12,
        )
        self.curve.set_data(np.arange(1, step + 1), self.history)
        self.chart.relim()
        self.chart.autoscale_view()
        if self.interactive:
            self.figure.canvas.draw_idle()
            self.figure.canvas.flush_events()

    def show(self) -> None:
        if not self.enabled:
            return
        import matplotlib.pyplot as plt

        if not self.interactive:
            self.figure.savefig("topopt.png", dpi=160)
        elif plt.fignum_exists(self.figure.number):
            plt.show(block=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--headless", action="store_true")
    args = parser.parse_args()
    if not (0 < VOLUME < 1 and 0 < MOVE <= 1 and STEPS >= 1 and PENALTY >= 1):
        raise ValueError("Check VOLUME, MOVE, STEPS and PENALTY.")
    ng.SetNumThreads(THREADS)
    mesh = bracket()
    triangles = np.array([[v.nr for v in e.vertices] for e in mesh.Elements()])
    active = np.array([e.mat == "active" for e in mesh.Elements()])
    if not active.any():
        raise ValueError("Name the designable faces 'active'.")
    area = ng.Integrate(ng.CF(1), mesh, element_wise=True).NumPy()[active]
    density = np.ones(mesh.ne)
    design = np.full(len(area), VOLUME)
    view = Display(not args.headless, mesh, triangles)
    filter_op = HelmholtzFilter(mesh, triangles[active], area)
    elasticity = Elasticity(mesh)

    start = perf_counter()
    with ng.TaskManager():
        for step in range(STEPS):
            density[active] = filter_op.apply(design)
            compliance, benefit = elasticity.solve(density)
            volume = np.average(density[active], weights=area)
            view.update(density, compliance, volume)
            if step + 1 == STEPS:
                break

            # Divide by area before applying the adjoint in the cell L2 inner product.
            sensitivity = filter_op.apply(benefit[active] / area)
            updated = oc_update(design, sensitivity, area)
            if np.max(np.abs(updated - design)) < TOLERANCE:
                break
            design = updated

    print(f"{mesh.ne} triangles, {len(view.history)} iterations in {perf_counter() - start:.2f} s")
    print(f"Compliance {compliance:.7g} N m, active volume {volume:.4%}")
    mesh.ngmesh.Save("structure.vol")
    np.save("density.npy", density)
    view.show()


if __name__ == "__main__":
    main()
