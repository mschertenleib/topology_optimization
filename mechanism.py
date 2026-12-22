"""Rigid-pad mechanism design. Edit the problem below. OCC faces in mm. Physical values in SI."""

from dataclasses import dataclass, field

import ngsolve as ng
import numpy as np

import fem
from density import cone, parameters, project
from geometry import (
    body,
    box,
    disk,  # noqa: F401
)


@dataclass
class Pad:
    region: object  # Netgen OCC face in mm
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
DOMAIN = box(0, 0, 100, 100)  # subtract holes here, e.g. - disk(50,50,6)
SOLID = box(0, 0, 5, 10) + box(0, 90, 5, 10)  # or None
H, THICKNESS, RADIUS = 0.00125, 0.005, 0.004
MIN_WALL, MIN_GAP = 0.003125, 0.003125
THRESHOLD_OFFSET = 0.15
MIRROR_Y = 0.05  # metres, or None to allow asymmetric designs
OUTPUT_ROTATION = "guided"  # guided, free, or soft
VOLUME = 0.30  # includes pads and passive solids
STAGES = ((1, 36), (2, 30), (4, 26), (8, 24), (16, 22), (24, 24))
PENALTIES = (3.0, 30.0, 300.0)
LIMIT_TOL = 1e-5  # normalized
AMPLIFICATION = None
PERIOD = 2.6


def fixed(x, y):  # node selector; can include interior points
    return np.isclose(x, 0) & (abs(y - 0.05) >= 0.04 - 1e-10)


PADS = {"in": Pad(box(0, 45, 5, 10)), "out": Pad(box(95, 45, 5, 10))}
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

    def __init__(self, grid=True, robust=False):
        b = self.b = body(
            DOMAIN,
            SOLID,
            H,
            grid,
            THICKNESS,
            pads=[pad.region for pad in PADS.values()],
        )
        self.names = [f"{name}.{axis}" for name in PADS for axis in "xyr"]
        n = b.mesh.nv
        self.R = np.zeros((2 * n, len(self.names)))
        s, active = b.solid, ~b.solid
        locked = np.flatnonzero(fixed(*b.xy.T))
        occupied = set(locked)
        b.lock(locked)
        self.clamps = locked
        self.edges = {}
        for k, (name, pad) in enumerate(PADS.items()):
            mask = b.tags == f"pad{k}"
            if not mask.any():
                raise ValueError(f"Empty pad: {name}")
            rows = [b.cells[j] for j in np.flatnonzero(mask)]
            nodes = np.unique(np.concatenate(rows))
            if occupied.intersection(nodes):
                raise ValueError(f"Pad overlaps support or another pad: {name}")
            occupied.update(nodes)
            b.lock(nodes)
            edges = np.vstack([np.c_[r, np.roll(r, -1)] for r in rows])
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
        radius, self.etas = parameters(
            robust, RADIUS, MIN_WALL, MIN_GAP, THRESHOLD_OFFSET
        )
        self.F = cone(b, radius)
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
        self.labels = ["dilated volume" if robust else "volume"] + [
            f"η={eta:g} {g.case} {g.dof} {side}"
            for eta in self.etas
            for g in GOALS
            for side, v in zip(("min", "max"), g.bounds)
            if v is not None
        ]
        if not active.any() or self.weights @ s >= VOLUME or VOLUME > 1:
            raise ValueError("Check volume and pad area")
        if DISPLAY[1] not in self.index:
            raise ValueError("Unknown DISPLAY coordinate")
        self.markers(DISPLAY[0])
        self.mirror = None
        if MIRROR_Y is not None:
            from scipy.spatial import cKDTree

            xy = b.center[active]
            dist, j = cKDTree(xy).query(xy * [1, -1] + [0, 2 * MIRROR_Y])
            if dist.max() < 1e-9 and np.array_equal(j[j], np.arange(len(j))):
                self.mirror = j
            else:
                import warnings

                warnings.warn(
                    "Design cells do not mirror exactly. Optimizing the full design."
                )
        self.steps = self.evaluations = 0
        self.check = connectivity(b)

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
        forces = np.empty_like(modes)
        for i, r in enumerate(self.R.T):
            fem.array(u)[:] = r
            z.data = K * u
            forces[:, i] = fem.array(z)
            u.data = b.inv * z
            modes[:, i] -= fem.array(u)
        # R.T K modes = (K R).T modes by symmetry.
        reduced = forces.T @ modes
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

    def score(self, rho):
        b = self.b
        self.responses(rho)
        vals = [0.0]
        grads = [np.zeros_like(rho)]
        # Combine objective sensitivities before expanding the adjoint to nodes.
        adj = {name: np.zeros_like(q) for name, q in self.q.items()}

        def derivative(case, z):
            fem.array(b.u.vec)[:] = self.modes @ self.q[case]
            fem.array(b.z.vec)[:] = self.modes @ z
            return b.gradient(rho, 3.0)

        for g in GOALS:
            i = self.index[g.dof]
            v = self.q[g.case][i]
            z = self.flex[g.case][:, i] / g.scale
            error = (v - g.target) / g.scale
            if g.mode == "target":
                vals[0] += 0.5 * g.weight * error**2
                adj[g.case] += g.weight * error * z
            elif g.mode != "limit":
                w = g.weight * (1 if g.mode == "min" else -1)
                vals[0] += w * error
                adj[g.case] += w * z
            if g.bounds != (None, None):
                dv = derivative(g.case, z)
                for sign, limit in zip((-1, 1), g.bounds):
                    if limit is not None:
                        vals.append(sign * (v - limit) / g.scale)
                        grads.append(sign * dv)
        for name, z in adj.items():
            if np.any(z):
                grads[0] += derivative(name, z)
        return np.asarray(vals), np.asarray(grads)

    def evaluate(self, x, beta):
        self.evaluations += 1
        self.beta = beta
        raw = self.s.astype(float)
        raw[self.active] = x
        t = self.F @ raw
        # Motion need not vary monotonically with density. Solve every field.
        # Keep the nominal modes for the live view and animation.
        fields = {}
        for eta in sorted(self.etas, key=lambda e: e == 0.5):
            rho, d = project(t, beta, eta, self.active, self.s)
            fields[eta] = rho, d, *self.score(rho)
        self.fields = {e: fields[e][0] for e in self.etas}
        self.rho = self.fields[0.5]
        self.volume = self.weights @ self.rho
        dil, dd, _, _ = fields[self.etas[0]]
        vals = [self.weights @ dil - VOLUME]
        grads = [dd * self.weights]
        obj = []
        for eta in self.etas:
            _, d, v, G = fields[eta]
            obj.append(d * G[0])
            vals.extend(v[1:])
            grads.extend(G[1:] * d)
        self.scores = np.array([fields[e][2][0] for e in self.etas])
        f = np.r_[self.scores, vals]
        G = (self.F.T @ np.vstack(obj + grads).T)[self.active].T
        if not np.isfinite(f).all() or not np.isfinite(G).all():
            raise ValueError("Nonfinite response. Check supports and connectivity.")
        return f, G

    def symmetric(self, G):
        # Orthogonal projection onto the subspace of mirror-paired variables.
        return G if self.mirror is None else 0.5 * (G + G[:, self.mirror])

    def candidate(self, best, cost, x):
        # Prefer a feasible candidate whose thresholded fields are continuous.
        if best is not None and not best[0] and cost >= best[1]:
            return best
        broken = not all(self.check(r) for r in self.fields.values())
        if best is None or (broken, cost) < best[:2]:
            return broken, cost, x.copy()
        return best

    def report(self, view, f, last=False):
        self.residual = f[len(self.etas) :]
        if last:
            self.flags = [eta for eta, r in self.fields.items() if not self.check(r)]
        if view is not None:
            view.show_design(self, np.r_[max(self.scores), self.residual], last)


def connectivity(b):
    """Check edge connectivity and multiple solid sectors at a common vertex."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components

    pairs, i, j = b.incidence

    def check(rho):
        solid = np.r_[rho >= 0.5, False]
        outline = pairs[solid[i] != solid[j]]
        if np.any(np.bincount(outline.ravel()) > 2):
            return False
        link = solid[i] & solid[j]
        ids = solid.cumsum() - 1
        n = int(solid.sum())
        graph = coo_matrix(
            (np.ones(link.sum()), (ids[i[link]], ids[j[link]])), shape=(n, n)
        )
        return connected_components(graph, directed=False, return_labels=False) == 1

    return check


def optimize(view=None, grid=True, robust=False):
    """Bounded L-BFGS with an augmented Lagrangian for all inequalities."""
    from scipy.optimize import minimize

    model = Model(grid, robust)
    n = len(model.etas)
    x = np.full(model.active.sum(), VOLUME)
    nc = len(model.labels)
    lam = np.zeros(nc)

    scales = np.ones(nc)
    scales[0] = 10.0

    def evaluate(x):
        nonlocal best, current, values
        f, G = model.evaluate(x, beta)
        # Differentiable worst-case approximation for L-BFGS-B.
        w = np.exp(12 * (f[:n] - max(f[:n])))
        cost = max(f[:n]) + np.log(w.mean()) / 12
        values = np.r_[cost, f[n:]]
        G = np.vstack([(w / w.sum()) @ G[:n], G[n:]])
        current = x.copy()
        if not np.isfinite(values).all() or not np.isfinite(G).all():
            raise ValueError("Nonfinite response: check supports and connectivity")
        if final and max(values[1:]) <= LIMIT_TOL:
            best = model.candidate(best, values[0], x)
        return model.symmetric(G)

    def objective(x):
        G = evaluate(x)
        c = values[1:] * scales
        mu = np.maximum(0.0, lam + penalty * c)
        return values[0] + (mu @ mu - lam @ lam) / (2 * penalty), G[0] + (
            mu * scales
        ) @ G[1:]

    def accepted(x):
        model.steps += 1
        if view is not None:
            if not np.array_equal(x, current):
                evaluate(x)
            model.report(view, np.r_[model.scores, values[1:]])

    for stage, (beta, steps) in enumerate(STAGES):
        final = stage == len(STAGES) - 1
        best = current = values = None
        for penalty in PENALTIES if final else PENALTIES[:2]:
            result = minimize(
                objective,
                x,
                jac=True,
                method="L-BFGS-B",
                bounds=[(0.0, 1.0)] * len(x),
                callback=accepted,
                options={"maxiter": steps, "maxcor": 15, "gtol": 1e-8, "ftol": 1e-12},
            )
            x = result.x
            if not np.array_equal(current, x):
                evaluate(x)
            if final and max(values[1:]) <= LIMIT_TOL:
                break
            lam = np.maximum(0.0, lam + penalty * scales * values[1:])
    if best is not None and not np.array_equal(x, best[2]):
        evaluate(best[2])
    model.report(view, np.r_[model.scores, values[1:]], True)
    return model


class MechanismView(fem.View):
    def __init__(self):
        case, key = DISPLAY
        unit = "µrad" if key.endswith(".r") else "µm"
        super().__init__("Mechanism", f"{case} • {key} [{unit}]", mechanism=True)
        self.report = self.info.text(0, 1, "", va="top", family="monospace", fontsize=9)

    def setup(self, b):
        super().setup(b)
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
        self.status = f"L-BFGS-B  worst {values[0]:.3g}  β {model.beta:.3g}  {model.evaluations} evals"
        if self.violation:
            self.status += f"\nOver {model.labels[np.argmax(values[1:])]} by {max(values[1:]):.2g} "
        if last and model.flags:
            self.violation = True
            self.status += "\nCheck connectivity at η = " + ", ".join(
                f"{e:g}" for e in model.flags
            )
        elif last:
            self.status += "\n← / →  change load case"
        self.details(case)
        self.update(
            model.b,
            model.rho,
            model.q[case][model.index[key]] * 1e6,
            model.volume,
            last,
            step=model.steps,
        )


def animate(view):
    """Cycle the final solution. Arrow keys select independent load cases."""
    from matplotlib.animation import FuncAnimation

    m = view.model
    b = m.b
    visible = m.rho > 0.01
    if isinstance(b.cells, list):
        # Repeat a triangle's final vertex for one vectorized gather per frame.
        cells = np.array(
            [(*row, row[-1]) if len(row) == 3 else row for row in b.cells]
        )[visible]
    else:
        cells = b.cells[visible]
    nodes = np.unique(cells)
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
        peak = np.linalg.norm(u[nodes], axis=1).max()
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

    args = fem.runtime(mechanism=True)
    view = MechanismView()
    with threadpool_limits(limits=1, user_api="blas"), ng.TaskManager():
        optimize(view, args.grid, args.robust)
    animate(view)
    view.finish()
