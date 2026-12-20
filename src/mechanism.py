"""Rigid-pad mechanism design. Edit the problem below. All quantities are SI."""

from collections.abc import Callable
from dataclasses import dataclass, field

import ngsolve as ng
import numpy as np

import fem


@dataclass
class Pad:
    region: Callable  # Boolean selector of square cells. All their nodes move rigidly.
    center: tuple | None = (
        None  # reference point for displacement and moment, default centroid
    )


@dataclass
class Case:
    loads: dict = field(default_factory=dict)  # N, N m
    prescribed: dict = field(default_factory=dict)  # m, rad (zero locks a DOF)
    springs: dict = field(default_factory=dict)  # N/m, N m/rad


@dataclass
class Goal:
    case: str
    dof: str
    scale: float  # characteristic motion in m or rad
    mode: str = "target"  # target, min, max, or limit (bounds only)
    target: float = 0.0
    weight: float = 1.0
    bounds: tuple = (None, None)  # signed lower and upper limits


# ---------- Example: self-guiding inverter ----------
OUTLINE = 0.001 * np.array([(0, 0), (100, 0), (100, 100), (0, 100)])
HOLES = []
H, THICKNESS, RADIUS = 0.00125, 0.005, 0.005
OUTPUT_ROTATION = "guided"  # guided, free, or soft
VOLUME = 0.30  # includes pads and passive solids
STAGES = (1.0, 2.0, 4.0, 8.0)
INNER_STEPS = 35
PENALTIES = (3.0, 30.0, 300.0)
LIMIT_TOL = 1e-5  # normalized
AMPLIFICATION = None
PERIOD = 2.6


def fixed(x, y):  # node selector; can include interior points
    return np.isclose(x, 0) & (abs(y - 0.05) >= 0.04 - 1e-10)


def solid(x, y):
    return (x < 0.005) & (abs(y - 0.05) > 0.04)


def void(x, y):
    return np.zeros_like(x, bool)


PADS = {
    "in": Pad(lambda x, y: (x < 0.005) & (abs(y - 0.05) < 0.005)),
    "out": Pad(lambda x, y: (x > 0.095) & (abs(y - 0.05) < 0.005)),
}
# Reference point motion: .x, .y (m), .r (counterclockwise radians).
SPRINGS = {"in.x": 2e6, "out.x": 1e6}
CASES = {
    "drive": Case({"in.x": 10.0}, springs=SPRINGS),
    "side_in": Case({"in.y": 1.0}, springs=SPRINGS),
    "side_out": Case({"out.y": 1.0}, springs=SPRINGS),
}
GOALS = [
    Goal("drive", "out.x", 1e-6, "min"),
    Goal("drive", "in.y", 0.10e-6),
    Goal("drive", "out.y", 0.10e-6),
    Goal("drive", "in.r", 2e-5),
    Goal("side_in", "in.y", 0.25e-6, weight=0.1),
    Goal("side_out", "out.y", 0.25e-6, weight=0.1),
]
# "guided" asks the design to suppress rotation during actuation.
# "free" leaves rotation unscored. "soft" additionally rewards torsional compliance.
if OUTPUT_ROTATION == "guided":
    GOALS.append(Goal("drive", "out.r", 2e-5))
elif OUTPUT_ROTATION == "soft":
    CASES["twist"] = Case({"out.r": 1e-3}, springs=SPRINGS)
    GOALS.append(Goal("twist", "out.r", 1e-4, target=1e-4))
elif OUTPUT_ROTATION != "free":
    raise ValueError("Unknown OUTPUT_ROTATION")
# GOALS[0]=Goal('drive','out.x',1e-6,'target',target=-2e-6)
# GOALS[2].bounds=(-50e-9,50e-9)
DISPLAY = ("drive", "out.x")


class Model:
    """Static condensation onto rigid translations and rotations of each pad."""

    def __init__(self):
        b = self.b = fem.Body(fem.mesh_for(OUTLINE, HOLES, H, True), THICKNESS, None)
        self.names = [f"{name}.{axis}" for name in PADS for axis in "xyr"]
        n = b.mesh.nv
        self.R = np.zeros((2 * n, len(self.names)))
        s, active = fem.masks(b, solid, void)
        locked = np.flatnonzero(fixed(*b.xy.T))
        occupied = set(locked)
        b.lock(locked)
        self.clamps = locked
        self.edges = {}
        for k, (name, pad) in enumerate(PADS.items()):
            mask = pad.region(*b.center.T)
            if not mask.any() or np.any(mask & ~(s | active)):
                raise ValueError(f"Empty pad or void overlap: {name}")
            s[mask] = True
            active[mask] = False
            rows = b.cells[mask]
            nodes = np.unique(rows)
            if occupied.intersection(nodes):
                raise ValueError(f"Pad overlaps support or another pad: {name}")
            occupied.update(nodes)
            b.lock(nodes)
            edges = np.stack([rows, np.roll(rows, -1, axis=1)], axis=-1).reshape(-1, 2)
            edges, count = np.unique(np.sort(edges, axis=1), axis=0, return_counts=True)
            self.edges[name] = edges[count == 1]
            center = (
                b.xy[nodes].mean(0) if pad.center is None else np.asarray(pad.center)
            )
            x, y = (b.xy[nodes] - center).T
            # u = translation + theta * (-y, x)
            self.R[nodes, 3 * k] = self.R[nodes + n, 3 * k + 1] = 1
            self.R[nodes, 3 * k + 2] = -y
            self.R[nodes + n, 3 * k + 2] = x
        self.s, self.active = s, active
        self.F = fem.cone(b, RADIUS)
        self.weights = b.area / b.area.sum()
        self.index = {key: i for i, key in enumerate(self.names)}
        for case in CASES.values():
            for key in case.loads.keys() | case.springs.keys() | case.prescribed.keys():
                self.index[key]
            if case.loads.keys() & case.prescribed.keys():
                raise ValueError("A loaded DOF is prescribed")
            if any(k < 0 for k in case.springs.values()):
                raise ValueError("Negative spring")
        for g in GOALS:
            if g.dof in CASES[g.case].prescribed:
                raise ValueError(f"Cannot optimize imposed motion {g.dof}")
            if (
                g.scale <= 0
                or g.weight < 0
                or g.mode not in ("min", "max", "target", "limit")
            ):
                raise ValueError(g)
            if g.mode == "limit" and g.bounds == (None, None):
                raise ValueError("Missing limits")
            self.index[g.dof]
        self.labels = ["volume"] + [
            f"{g.case} {g.dof} {side}"
            for g in GOALS
            for side, v in zip(("min", "max"), g.bounds)
            if v is not None
        ]
        if not active.any() or self.weights @ s >= VOLUME or VOLUME > 1:
            raise ValueError("Check volume and pad area")
        if DISPLAY[1] not in self.index:
            raise ValueError("Unknown DISPLAY coordinate")
        self.markers(DISPLAY[0])

    def markers(self, name):
        b = self.b
        loads = CASES[name].loads
        b.markers = []
        for pad, edges in self.edges.items():
            force = np.array([loads.get(pad + "." + axis, 0.0) for axis in "xy"])
            driven = bool(
                np.any(force)
                or loads.get(pad + ".r", 0.0)
                or any(key.startswith(pad + ".") for key in CASES[name].prescribed)
            )
            b.markers.append(
                (
                    edges,
                    force if np.any(force) else None,
                    "#e75631" if driven else "#9852bf",
                )
            )

    def condense(self, rho):
        # Each column solves the interior equilibrium for one unit pad motion.
        b = self.b
        K = b.factor(rho, 3.0)
        u, z = b.u.vec, b.z.vec
        modes = self.R.copy()
        reduced = np.empty((len(self.names), len(self.names)))
        for i, r in enumerate(self.R.T):
            fem.array(u)[:] = r
            z.data = K * u
            u.data = b.inv * z
            modes[:, i] -= fem.array(u)
            fem.array(u)[:] = modes[:, i]
            z.data = K * u
            reduced[:, i] = self.R.T @ fem.array(z)
        self.modes = modes
        return 0.5 * (reduced + reduced.T)

    def responses(self, rho):
        S = self.condense(rho)
        self.q = {}
        self.flex = {}
        for name, case in CASES.items():
            K = S + np.diag([case.springs.get(d, 0.0) for d in self.names])
            f = np.array([case.loads.get(d, 0.0) for d in self.names])
            q = np.array([case.prescribed.get(d, 0.0) for d in self.names], float)
            free = np.array([d not in case.prescribed for d in self.names])
            C = np.zeros_like(K)
            block = K[np.ix_(free, free)]
            if block.size:
                try:
                    np.linalg.cholesky(block)
                    C[np.ix_(free, free)] = np.linalg.inv(block)
                except np.linalg.LinAlgError as exc:
                    raise ValueError(f"Underconstrained case {name}") from exc
            self.flex[name] = C
            self.q[name] = q + C @ (f - K @ q)

    def evaluate(self, x, beta):
        b = self.b
        raw = self.s.astype(float)
        raw[self.active] = x
        t = np.tanh(beta * (self.F @ raw - 0.5))
        norm = 2 * np.tanh(beta * 0.5)
        rho = self.rho = 0.5 + t / norm
        rho[~self.active] = self.s[~self.active]
        d = self.active * beta * (1 - t * t) / norm

        def pull(g):
            return (self.F.T @ (g * d))[self.active]

        self.responses(rho)
        self.volume = self.weights @ rho
        vals = [0.0, self.volume - VOLUME]
        grads = [np.zeros_like(x), pull(self.weights)]
        # z = K^-1 e_i in the reduced system. Expand both fields to integrate
        # -z^T dK u, including the imposed component of the primal displacement.
        cache = {}
        for g in GOALS:
            i = self.index[g.dof]
            q = self.q[g.case]
            v = q[i]
            key = (g.case, i)
            if key not in cache:
                fem.array(b.u.vec)[:] = self.modes @ q
                fem.array(b.z.vec)[:] = self.modes @ self.flex[g.case][:, i]
                cache[key] = pull(b.gradient(rho, 3.0))
            dv = cache[key] / g.scale
            error = (v - g.target) / g.scale
            if g.mode == "target":
                vals[0] += 0.5 * g.weight * error**2
                grads[0] += g.weight * error * dv
            elif g.mode != "limit":
                w = g.weight * (1 if g.mode == "min" else -1)
                vals[0] += w * error
                grads[0] += w * dv
            for sign, limit in zip((-1, 1), g.bounds):
                if limit is not None:
                    vals.append(sign * (v - limit) / g.scale)
                    grads.append(sign * dv)
        return np.asarray(vals), np.asarray(grads)


def optimize(view=None):
    """Bounded L-BFGS with an augmented Lagrangian for all inequalities."""
    from scipy.optimize import minimize

    model = Model()
    x = np.full(model.active.sum(), VOLUME)
    nc = len(model.labels)
    lam = np.zeros(nc)

    def objective(x):
        nonlocal best
        vals, G = model.evaluate(x, beta)
        if not np.isfinite(vals).all() or not np.isfinite(G).all():
            raise ValueError("Nonfinite response: check supports and connectivity")
        if max(vals[1:]) <= 0 and (best is None or vals[0] < best[0]):
            best = vals[0], x.copy()
        if view is not None:
            view.show_design(model, vals)
        c = vals[1:] * scales
        mu = np.maximum(0.0, lam + penalty * c)
        return vals[0] + (mu @ mu - lam @ lam) / (2 * penalty), G[0] + (
            mu * scales
        ) @ G[1:]

    scales = np.ones(nc)
    scales[0] = 10.0
    for beta in STAGES:
        best = None
        for penalty in PENALTIES:
            result = minimize(
                objective,
                x,
                jac=True,
                method="L-BFGS-B",
                bounds=[(0.0, 1.0)] * len(x),
                options={
                    "maxiter": INNER_STEPS,
                    "maxcor": 15,
                    "gtol": 1e-8,
                    "ftol": 1e-12,
                },
            )
            x = result.x
            values, _ = model.evaluate(x, beta)
            lam = np.maximum(0.0, lam + penalty * scales * values[1:])
    # Prefer the best feasible final-projection iterate if a penalty step crossed a limit.
    if best is not None and (max(values[1:]) > 0 or best[0] < values[0]):
        values, _ = model.evaluate(best[1], beta)
    model.residual = values[1:]
    if view is not None:
        view.show_design(model, values, True)
    return model


class MechanismView(fem.View):
    def __init__(self):
        case, key = DISPLAY
        unit = "µrad" if key.endswith(".r") else "µm"
        super().__init__("Mechanism", f"{case} • {key} [{unit}]")
        self.fig.set_size_inches(12, 6)
        self.ax.get_subplotspec().get_gridspec().set_width_ratios([1.45, 1])
        self.graph.remove()
        grid = (
            self.fig.axes[0]
            .get_subplotspec()
            .get_gridspec()[0, 1]
            .subgridspec(2, 1, height_ratios=[3, 2])
        )
        self.graph = self.fig.add_subplot(grid[0])
        self.graph.set(xlabel="Evaluation", ylabel=f"{case} • {key} [{unit}]")
        self.graph.grid(alpha=0.2)
        (self.line,) = self.graph.plot([], [], color="#10796f")
        info = self.fig.add_subplot(grid[1])
        info.axis("off")
        self.report = info.text(0, 1, "", va="top", family="monospace", fontsize=9)

        self.report.set_in_layout(False)

    def setup(self, b, s, active):
        super().setup(b, s, active)
        xy = b.xy[self.model.clamps] * 1000
        self.ax.scatter(*xy.T, s=14, color="#159186", zorder=4)

    def details(self, case):
        lines = [
            f"{case}   •   µm / µrad",
            "",
            f"{'Pad':<8} {'x':>10} {'y':>10} {'θ':>10}",
        ]
        for name, (x, y, r) in zip(PADS, self.model.q[case].reshape(-1, 3) * 1e6):
            lines.append(f"{name:<8} {x:10.4g} {y:10.4g} {r:10.4g}")
        self.report.set_text("\n".join(lines + ["", self.status]))
        self.report.set_color("#b33927" if self.violation else "#204650")

    def show_design(self, model, values, last=False):
        self.model = model
        case, key = DISPLAY
        self.violation = max(values[1:]) > LIMIT_TOL
        self.status = f"Objective {values[0]:.4g}"
        if self.violation:
            self.status += f"\nOver {model.labels[np.argmax(values[1:])]} by {max(values[1:]):.2g} "
        if last:
            self.status += "\n← / →  change load case"
        self.details(case)
        self.update(
            model.b,
            model.s,
            model.active,
            model.rho,
            model.q[case][model.index[key]] * 1e6,
            model.volume,
            last,
        )


def animate(view):
    """Cycle the final solution. Arrow keys select independent load cases."""
    from matplotlib.animation import FuncAnimation

    m = view.model
    b = m.b
    visible = m.rho > 0.01
    cells = b.cells[visible]
    view.field.set_array(m.rho[visible])
    title = view.ax.get_title()
    view.ax.set_autoscale_on(False)
    cases = list(CASES)
    index = cases.index(DISPLAY[0])
    frames = max(2, round(30 * PERIOD))
    u = scale = None

    def select():
        nonlocal u, scale
        name = cases[index]
        u = (m.modes @ m.q[name]).reshape(2, -1).T
        peak = np.linalg.norm(u[np.unique(cells)], axis=1).max()
        scale = (
            AMPLIFICATION
            if AMPLIFICATION is not None
            else (0.055 * np.ptp(b.xy, axis=0).max() / peak if peak > 1e-15 else 1.0)
        )
        view.ax.set_title(f"{title}  ·  ×{scale:.1f}")
        view.details(name)
        m.markers(name)
        for i, (line, edges, arrow, delta) in enumerate(view.ports):
            if arrow is not None:
                arrow.remove()
            _, force, color = b.markers[i]
            line.set_color(color)
            arrow = delta = None
            if force is not None:
                delta = force / np.linalg.norm(force) * np.ptp(b.xy, axis=0).max() * 90
                arrow = view.ax.annotate(
                    "",
                    (0, 0),
                    (0, 0),
                    arrowprops={"arrowstyle": "-|>", "color": color, "lw": 2},
                )
            view.ports[i] = (line, edges, arrow, delta)

    def change(event):
        nonlocal index
        if event.key in ("left", "right"):
            index = (index + (1 if event.key == "right" else -1)) % len(cases)
            select()
            draw(0)

    select()
    view.fig.canvas.mpl_connect("key_press_event", change)

    def draw(frame):
        fraction = 0.5 - 0.5 * np.cos(2 * np.pi * frame / frames)
        xy = 1000 * (b.xy + scale * fraction * u)
        view.field.set_verts(xy[cells])
        for layer, indices in view.overlays:
            layer.set_verts(xy[indices])
        for line, edges, arrow, delta in view.ports:
            line.set_segments(xy[edges])
            if arrow is not None:
                center = xy[edges].mean(axis=(0, 1))
                arrow.xy = center
                arrow.set_position(center - delta)

    view.animation = FuncAnimation(
        view.fig,
        draw,
        frames=frames,
        interval=1000 * PERIOD / frames,
        repeat=True,
        cache_frame_data=False,
    )
    view.fig.canvas.draw()
    return draw


if __name__ == "__main__":
    from threadpoolctl import threadpool_limits

    fem.runtime()
    view = MechanismView()
    with threadpool_limits(limits=1, user_api="blas"), ng.TaskManager():
        optimize(view)
    animate(view)
    view.finish()
