"""Fixed-mesh SIMP. All geometry, boundary conditions and settings are in problem.py."""

from collections import deque
from dataclasses import dataclass

import ngsolve as ng
import numpy as np
from scipy.optimize import brentq
from scipy.spatial import cKDTree
from threadpoolctl import threadpool_limits

import fem
import geometry as geo
import problem as p
from density import cone, parameters, project


def select(b, region):
    if isinstance(region, str):
        edges = b.segments[b.labels == region]
        return np.unique(edges), edges
    if callable(region):
        ids = np.flatnonzero(np.broadcast_to(region(*(b.xy / p.mm).T), (len(b.xy),)))
        edges = b.boundary[np.all(np.isin(b.boundary, ids), axis=1)]
        return ids, edges
    d, ids = cKDTree(b.xy / p.mm).query(geo.points(region))
    if np.any(d > 1e-5):
        raise ValueError("Attachment missing from mesh")
    return np.unique(ids), np.empty((0, 2), int)


def attach(b):
    if not p.SUPPORTS or not p.CASES:
        raise ValueError("Specify supports and load cases")
    for support in p.SUPPORTS:
        ids, edges = select(b, support.region)
        if not len(ids) or support.axes not in ("x", "y", "xy"):
            raise ValueError(f"Invalid support {support}")
        for axis in support.axes:
            for i in ids:
                b.free[int(i) + (axis == "y") * b.nd] = False
        b.node_markers.append((ids, "#00997c", "s"))
    b.forces = []
    for case in p.CASES:
        if case.weight <= 0 or not case.loads:
            raise ValueError("Invalid case")
        f = b.u.vec.CreateVector()
        v = fem.array(f).reshape(2, -1)
        v.fill(0)
        for load in case.loads:
            ids, edges = select(b, load.region)
            force = np.asarray(load.force, float)
            if not len(ids) or not np.linalg.norm(force):
                raise ValueError(f"Empty load in {case.name}")
            if load.boundary and not len(geo.points(load.region)):
                if not len(edges):
                    raise ValueError("Empty loaded boundary")
                lengths = np.linalg.norm(b.xy[edges[:, 0]] - b.xy[edges[:, 1]], axis=1)
                w = np.bincount(
                    edges.ravel(), np.repeat(lengths, 2), minlength=b.mesh.nv
                ) / (2 * lengths.sum())
                v[:, : b.mesh.nv] += force[:, None] * w
            else:
                v[:, ids] += force[:, None] / len(ids)
                edges = np.c_[ids, ids]
            b.markers.append((edges, force, "#db5b27"))
        if not np.linalg.norm(v.ravel()[np.array(list(b.free))]):
            raise ValueError("Load on fixed DOFs only")
        b.forces.append(f)


def body(grid=False):
    selectors = [s.region for s in p.SUPPORTS] + [
        l.region for case in p.CASES for l in case.loads
    ]
    b = geo.body(
        p.DOMAIN,
        p.SOLID,
        p.GRID_H if grid else p.TRI_H,
        grid,
        p.THICKNESS,
        p.YOUNG,
        p.POISSON,
        selectors,
    )
    attach(b)
    return b


def evaluate(b, rho, power):
    """Weighted compliance with one factorization shared by all independent loads."""
    b.factor(rho, power)
    total = 0.0
    energy = np.zeros(len(rho))
    for case, f in zip(p.CASES, b.forces, strict=True):
        b.u.vec.data = b.inv * f
        c = ng.InnerProduct(f, b.u.vec)
        if not np.isfinite(c) or c <= 0:
            raise ValueError("Invalid equilibrium. Check supports and connectivity.")
        energy += (
            case.weight
            * ng.Integrate(b.strain_energy, b.mesh, element_wise=True, order=2).NumPy()
        )
        total += case.weight * c
    return total, energy


@dataclass
class Result:
    rho: np.ndarray
    compliance: float
    volumes: tuple
    steps: int
    converged: bool


def optimize(b, robust=False, view=None):
    radius, etas = parameters(
        robust, p.FILTER_RADIUS, p.MIN_WALL_MM * p.mm, p.MIN_GAP_MM * p.mm
    )
    H = cone(b, radius)
    s, active = b.solid, ~b.solid
    w = b.area * active
    if not 0 < p.VOLUME < 1 or w.sum() == 0:
        raise ValueError("Check active area and volume")
    w /= w.sum()
    x = np.where(active, p.VOLUME, s.astype(float))
    schedule = dict(p.BETA_STAGES)
    history = deque(maxlen=p.PATIENCE)
    converged = False
    last = None
    if 0 not in schedule or min(schedule.values()) <= 0:
        raise ValueError("Use positive projection sharpness starting at step zero")

    def physical(t, eta):
        return project(t, beta, eta, active, s)

    def volume():
        return w @ physical(H @ x, 0.5)[0]

    def restore():
        y = x[active]

        def residual(shift):
            x[active] = np.clip(y + shift, 1.0e-6, 1.0)
            return volume() - p.VOLUME

        if residual(-1) > 0 or residual(1) < 0:
            raise ValueError("Volume infeasible at current radius and projection")
        residual(brentq(residual, -1.0, 1.0))

    for k in range(p.MAX_STEPS + 1):
        if k in schedule:
            beta = schedule[k]
            restore()
            history.clear()
            last = None
        t = H @ x
        rho, dn = physical(t, 0.5)
        er, de = physical(t, etas[-1]) if robust else (rho, dn)
        dd = physical(t, etas[0])[1] if robust else dn
        power = min(3.0, 1.5 + k / 20)
        c, energy = evaluate(b, er, power)
        if last is not None:
            change = np.abs(rho - last)
            history.append((w @ change, change.max(), c))
        if (
            k >= max(p.MIN_STEPS, max(schedule) + p.PATIENCE, 30 + p.PATIENCE)
            and len(history) == p.PATIENCE
        ):
            avg, local, cost = np.array(history).T
            converged = (
                max(avg) <= p.CHANGE_TOL
                and max(local) <= p.LOCAL_TOL
                and np.ptp(cost) / max(cost) <= p.OBJECTIVE_TOL
            )
        if view is not None:
            view.update(b, rho, c, w @ rho, converged or k == p.MAX_STEPS)
        if converged or k == p.MAX_STEPS:
            break
        last = rho
        benefit = H.T @ (de * power * (1 - fem.FLOOR) * er ** (power - 1) * energy)
        cost = H.T @ (dd * w)
        gain = benefit[active] / np.maximum(cost[active], 1e-24)
        y = x[active]
        move = p.MOVE / max(1, np.sqrt(beta))
        lo, hi = np.maximum(1e-6, y - move), np.minimum(1, y + move)
        base = y * np.maximum(gain, 1e-26) ** (0.25 if robust else 0.19)

        def residual(z, base=base, lo=lo, hi=hi):
            x[active] = np.clip(base / np.exp(z), lo, hi)
            return volume() - p.VOLUME

        residual(brentq(residual, -55.0, 55.0, xtol=1e-8))
    vols = tuple(w @ physical(t, eta)[0] for eta in etas)
    if view:
        state = "Converged" if converged else "Iteration cap reached"
        view.ax.set_title(f"{state} • {k} updates • {w @ rho:.2%} active")
        view.fig.canvas.draw_idle()
    return Result(rho, c, vols, k, converged)


def main():
    args = fem.runtime()
    view = fem.View(
        "Compliance", "Eroded compliance [J]" if args.robust else "Compliance [J]"
    )

    with threadpool_limits(limits=1, user_api="blas"), ng.TaskManager():
        b = body(args.grid)
        optimize(b, args.robust, view)
    view.finish()


if __name__ == "__main__":
    main()
