"""Static compliance optimization. Geometry, masks and forces live in fem.py."""

from dataclasses import dataclass
from itertools import pairwise

import ngsolve as ng
import numpy as np
from scipy.optimize import brentq, minimize
from threadpoolctl import threadpool_limits

import fem
from adapt import MAX_DEPTH, remesh
from stress import Stress

GRID_H, TRI_H = 0.001, 0.002
REMESH_AT = (25, 50, 75, 95)
STEPS, VOLUME, RADIUS = 110, 0.30, 0.003
THRESHOLDS = (0.35, 0.5, 0.65)  # dilated, nominal, eroded
STRESS_LIMIT = 30e6  # Pa, example only
COMPLIANCE_LIMIT = None  # optional final acceptance check, J


@dataclass
class Result:
    b: fem.Body
    field: np.ndarray
    rho: np.ndarray
    compliance: float
    stress: np.ndarray
    volumes: tuple
    target: float
    robust: bool
    constrained: bool


class Design:
    def __init__(self, b):
        self.b = b
        self.s, self.active = fem.masks(b, fem.solid, fem.void)
        self.H = fem.cone(b, RADIUS)
        self.w = b.area * self.active
        self.w /= self.w.sum()
        self.stress = Stress(b)

    def project(self, t, beta, eta):
        if beta:
            a = np.tanh(beta * eta)
            z = np.tanh(beta * (t - eta))
            norm = a + np.tanh(beta * (1 - eta))
            v, d = (a + z) / norm, beta * (1 - z * z) / norm
        else:
            v, d = t.copy(), np.ones_like(t)
        v[~self.active] = self.s[~self.active]
        return v, d * self.active

    def volume(self, t, beta):
        if not beta:
            return self.w @ t
        a = np.tanh(0.5 * beta)
        return 0.5 + 0.5 * (self.w @ np.tanh(beta * (t - 0.5))) / a

    def restore(self, x, beta):
        x[~self.active] = self.s[~self.active]
        lo, hi = -1.0, 1.0
        y = x[self.active].copy()
        for _ in range(30):
            mid = (lo + hi) / 2
            x[self.active] = np.clip(y + mid, 1e-5, 1)
            if self.volume(self.H @ x, beta) < VOLUME:
                lo = mid
            else:
                hi = mid
        if abs(self.volume(self.H @ x, beta) - VOLUME) > 1e-6:
            raise ValueError("Infeasible active volume")

    def oc(self, x, t, beta, p):
        # Use eroded compliance and dilated cost. Recalibrate the dilated
        # budget every step by solving for the nominal volume along the OC move.
        er, de = self.project(t, beta, THRESHOLDS[2])
        _, dd = self.project(t, beta, THRESHOLDS[0])
        c, dc = self.b.solve(er, p)
        a = self.active
        cost = (self.H.T @ (dd * self.w))[a]
        gain = -(self.H.T @ (dc * de))[a] / np.maximum(cost, 1e-20)
        raw = x[a]
        move = 0.2 / max(1, np.sqrt(beta))
        low, high = np.maximum(raw - move, 1e-5), np.minimum(raw + move, 1.0)
        base = raw * np.sqrt(np.maximum(gain, 0))
        # Solve in log multiplier space, avoiding many sparse products at an
        # excessively large upper bound. Zero-gain cells stay at their lower bound.
        dv = self.H.T @ self.w

        def excess(log_lam):
            x[a] = np.clip(base / np.exp(log_lam), low, high)
            return (self.volume(self.H @ x, beta) if beta else dv @ x) - VOLUME

        left, right = -45.0, np.log(max(base.max() / 1e-5, 1e-12))
        if excess(left) > 0 and excess(right) < 0:
            root = brentq(excess, left, right, xtol=1e-9)
            excess(root)
        return c

    def constrained_step(self, x, beta, p, steps, report):
        # Aggregate local penalties, retaining an independent multiplier per cell.
        a = self.active
        lam = np.zeros(len(x))
        lv = 0.0
        ref = self.b.solve(self.project(self.H @ x, beta, THRESHOLDS[2])[0], p)[0]

        def objective(y):
            x[a] = y
            t = self.H @ x
            er, de = self.project(t, beta, THRESHOLDS[2])
            nom, dn = self.project(t, beta, THRESHOLDS[1])
            dil, dd = self.project(t, beta, THRESHOLDS[0])
            c, dc = self.b.solve(er, p)
            if beta:
                self.b.solve(nom, p)
            val, ds, _ = self.stress.penalty(nom, p, STRESS_LIMIT, lam, mu)
            # Nominal volume cap plus a dilated budget updated each outer iteration.
            excess = 0.5 * (self.w @ (nom + dil) - VOLUME - budget)
            l = lv + 1000 * excess
            value = c / ref + val + lv * excess + 500 * excess**2
            dt = dc * de / ref + ds * dn + 0.5 * l * self.w * (dn + dd)
            return value, (self.H.T @ dt)[a]

        def callback(y):
            x[a] = y
            t = self.H @ x
            report(
                self.project(t, beta, THRESHOLDS[1])[0],
                ng.InnerProduct(self.b.u.vec, self.b.f),
            )

        for k, mu in enumerate((50.0, 500.0, 5000.0)):
            t = self.H @ x
            budget = VOLUME + self.w @ (
                self.project(t, beta, THRESHOLDS[0])[0]
                - self.project(t, beta, THRESHOLDS[1])[0]
            )
            result = minimize(
                objective,
                x[a],
                jac=True,
                method="L-BFGS-B",
                bounds=[(1e-5, 1.0)] * a.sum(),
                callback=callback,
                options={"maxiter": (steps + k) // 3, "ftol": 1e-11, "gtol": 1e-9},
            )
            x[a] = result.x
            objective(result.x)
            t = self.H @ x
            nom = self.project(t, beta, THRESHOLDS[1])[0]
            dil = self.project(t, beta, THRESHOLDS[0])[0]
            lam = np.maximum(
                0, lam + mu * (np.sqrt(nom) * self.stress.vm / STRESS_LIMIT - 1)
            )
            lv += 500 * (self.w @ (nom + dil) - VOLUME - budget)
        self.restore(x, beta)


def optimize(
    grid, view=None, adaptive=False, robust=False, stress=False, levels=MAX_DEPTH
):
    if not (0 < THRESHOLDS[0] < THRESHOLDS[1] == 0.5 < THRESHOLDS[2] < 1):
        raise ValueError("Expected thresholds below, at and above 0.5")
    if not 0 < VOLUME < 1 or RADIUS <= 0 or STRESS_LIMIT <= 0:
        raise ValueError("Invalid volume, filter or stress limit")
    base = fem.bracket(GRID_H if grid else TRI_H, grid)
    b = base
    x = np.full(b.mesh.ne, VOLUME)

    def show(rho, c, end=False):
        if view is not None:
            view.update(b, d.s, d.active, rho, c, d.w @ rho, end)

    stages = sorted(
        {0, STEPS, *[k for k in (*REMESH_AT, 25, 50, 75, 95) if 0 < k < STEPS]}
    )
    d = None
    prev = 0.0
    for start, stop in pairwise(stages):
        beta = (
            (1.0, 2.0, 4.0, 8.0, 16.0)[
                np.searchsorted([25, 50, 75, 95], start, side="right")
            ]
            if robust
            else 0.0
        )
        if start and adaptive and start in REMESH_AT:
            depth = min(levels, REMESH_AT.index(start) + 1)
            b, x = remesh(
                base, b, x, d.project(d.H @ x, prev, 0.5)[0], grid, GRID_H, depth
            )
        if not start or (adaptive and start in REMESH_AT):
            d = Design(b)
        d.restore(x, beta)
        if stress and start >= 25:
            d.constrained_step(x, beta, 3.0, stop - start, show)
        else:
            for step in range(start, stop):
                t = d.H @ x
                c = d.oc(x, t, beta, min(3.0, 1.5 + step / 20))
                show(d.project(t, beta, THRESHOLDS[1])[0], c)
        prev = beta
    t = d.H @ x
    rho = d.project(t, beta, THRESHOLDS[1])[0]
    c, _ = b.solve(rho, 3.0)
    vm = np.sqrt(rho) * d.stress.recover()
    volumes = tuple(d.w @ d.project(t, beta, e)[0] for e in THRESHOLDS)
    show(rho, c, True)
    if stress and vm.max() > STRESS_LIMIT:
        import warnings

        warnings.warn(
            f"Relaxed peak {vm.max() / 1e6:.2f} MPa exceeds {STRESS_LIMIT / 1e6:.2f} MPa"
        )
    if view:
        view.graph.set_ylabel(
            "Nominal compliance [J]" if not robust else "Compliance [J] • final nominal"
        )
        view.ax.set_title(
            f"{b.mesh.ne:,} cells   ·   active {volumes[1]:.2%}   ·   relaxed peak {vm.max() / 1e6:.1f} MPa",
            color="firebrick" if stress and vm.max() > STRESS_LIMIT else "black",
        )
        view.fig.canvas.draw_idle()
    return Result(b, t, rho, c, vm, volumes, VOLUME, robust, stress)


def main():
    args = fem.runtime(grid=True)
    view = fem.View("Compliance", "Compliance [J]")
    if args.robust:
        view.graph.set_ylabel(
            "Eroded compliance [J]"
            if not args.stress
            else "Compliance [J] • mixed stages"
        )
    with threadpool_limits(limits=1, user_api="blas"), ng.TaskManager():
        result = optimize(
            args.grid, view, args.adaptive, args.robust, args.stress, args.levels
        )
        if args.cad or args.shape or args.export:
            import reconstruction

            reconstruction.run(
                result, args.shape, args.export, STRESS_LIMIT, COMPLIANCE_LIMIT
            )
    import matplotlib.pyplot as plt

    plt.show(block=True)


if __name__ == "__main__":
    main()
