"""Rebuild a closed profile in metres and solve on the actual polygon."""

from dataclasses import dataclass

import contourpy
import numpy as np
import shapely as sh
from scipy.ndimage import gaussian_filter
from scipy.spatial import cKDTree
from shapely.geometry import Polygon

import fem
from stress import Stress

PITCH = 0.00020
SMOOTH = 0.00045
CLEAN_RADIUS = 0.00085
CHORD = 0.000045
MESH_H = 0.00135
EDGE_H = 0.00065
SHAPE_STEPS = 5
VERIFY_H = 0.00085
GAUGE = 0.0015  # check topology under both offsets by half this width


def polygon(loops):
    return sh.union_all([Polygon(p) for p in loops])


DOMAIN = Polygon(fem.OUTLINE, fem.HOLES)
FREE = DOMAIN.difference(polygon(fem.VOIDS))
KEEP = polygon(fem.SOLIDS).intersection(FREE)
ACTIVE_AREA = FREE.area - KEEP.area


def clean(g):
    # Round concave corners and remove narrow slivers, then restore exact interfaces.
    r = CLEAN_RADIUS
    g = g.buffer(r).buffer(-2 * r).buffer(r).simplify(CHORD)
    g = g.intersection(FREE).union(KEEP)
    g = sh.set_precision(g, 1e-9).simplify(1e-10)
    parts = [p for p in sh.get_parts(g) if p.area > 0]
    if not parts:
        return None
    main = max(parts, key=lambda p: p.area)
    if KEEP.difference(main).area > 1e-12:
        return None
    # Remove tiny enclosed voids without sealing prescribed holes.
    main = Polygon(
        main.exterior,
        [ring for ring in main.interiors if Polygon(ring).area > np.pi * r * r],
    )
    main = main.intersection(FREE).simplify(1e-10)
    if main.geom_type != "Polygon" or not main.is_valid:
        return None
    return sh.orient_polygons(main)


def fraction(g):
    return (g.area - KEEP.area) / ACTIVE_AREA


def reconstruct(result):
    # Interpolate the pre-projection field onto a fine lattice. Pad the lattice
    # externally so the contour closes before clipping to the design polygon.
    x0, y0, x1, y1 = DOMAIN.bounds
    x = np.arange(x0 - 2 * PITCH, x1 + 3 * PITCH, PITCH)
    y = np.arange(y0 - 2 * PITCH, y1 + 3 * PITCH, PITCH)
    X, Y = np.meshgrid(x, y)
    b = result.b
    t = result.field.copy()
    t[fem.solid(*b.center.T)] = 1
    t[fem.void(*b.center.T)] = 0
    tree = cKDTree(b.center)
    z = np.empty_like(X)
    for i in range(0, len(y), 50):
        sl = slice(i, i + 50)
        d, j = tree.query(np.stack((X[sl], Y[sl]), -1), k=8)
        w = 1 / (d * d + (0.5 * PITCH) ** 2)
        z[sl] = (w * t[j]).sum(-1) / w.sum(-1)
    z = gaussian_filter(z, SMOOTH / PITCH)
    gen = contourpy.contour_generator(x=x, y=y, z=z, fill_type="OuterOffset")

    def profile(level):
        paths, offsets = gen.filled(level, 2.0)
        parts = []
        for path, offset in zip(paths, offsets):
            rings = np.split(path, offset[1:-1])
            parts.append(Polygon(rings[0], rings[1:]))
        return clean(sh.union_all(parts).union(KEEP))

    lo, hi = 0.05, 0.95
    best = None
    for _ in range(14):
        mid = (lo + hi) / 2
        g = profile(mid)
        if g is None:
            hi = mid
        elif fraction(g) > result.target:
            lo = mid
        else:
            hi = mid
            if best is None or g.area > best.area:
                best = g
    if best is None or fraction(best) < result.target - 0.015:
        raise ValueError(
            "No connected profile near target volume. Check the load path, passive regions or CLEAN_RADIUS."
        )
    return best


def loops(g):
    return [np.asarray(r.coords)[:-1] for r in [g.exterior, *g.interiors]]


@dataclass
class Analysis:
    g: Polygon
    b: fem.Body
    c: float
    vm: np.ndarray
    energy: np.ndarray


def analyze(g, h=MESH_H, refine=None):
    rings = loops(g)
    points = np.vstack(rings)
    size = min(EDGE_H, 0.65 * h)
    sizes = [(x, y, size) for x, y in points]
    if refine is not None:
        hot = refine.b.center[refine.vm > np.quantile(refine.vm, 0.97)]
        sizes.extend((x, y, 0.4 * h) for x, y in hot)
    mesh = fem.mesh_for(rings[0], rings[1:], h, False, sizes)
    b = fem.Body(mesh, fem.THICKNESS, fem.fixed, fem.loaded, fem.FORCE)
    if abs(b.area.sum() - g.area) > 1e-6 * g.area:
        raise ValueError("Profile mesh area mismatch")
    c, dc = b.solve(np.ones(mesh.ne), 1.0)
    if not np.isfinite(c) or c <= 0:
        raise ValueError("Invalid solid compliance")
    return Analysis(g, b, c, Stress(b).recover(), -dc / b.area)


def offset_screen(g):
    """Detect vanished holes and broken ligaments, not a proof of local thickness."""
    for delta in (-GAUGE / 2, GAUGE / 2):
        shifted = g.buffer(delta)
        if (
            shifted.is_empty
            or shifted.geom_type != "Polygon"
            or len(shifted.interiors) != len(g.interiors)
        ):
            return False
    return True


def trial_generator(a):
    """Approximate Hadamard compliance descent on traction-free boundaries.

    Positive outward speed adds material near high strain energy. A scalar
    offset projects the smoothed normal updates onto the area constraint.
    """
    from scipy.ndimage import gaussian_filter1d

    tree = cKDTree(a.b.center)
    rings = []
    ref = np.percentile(a.energy, 85)
    for points in loops(a.g):
        # Resample nearly uniformly for arclength smoothing, retaining corners.
        end = np.roll(points, -1, axis=0)
        ns = np.maximum(
            1, np.ceil(np.linalg.norm(end - points, axis=1) / EDGE_H).astype(int)
        )
        u = np.concatenate([np.arange(n) / n for n in ns])
        p = (
            np.repeat(points, ns, axis=0)
            + np.repeat(end - points, ns, axis=0) * u[:, None]
        )
        tangent = np.roll(p, -1, axis=0) - np.roll(p, 1, axis=0)
        normal = tangent[:, ::-1] * [1.0, -1.0]
        normal /= np.maximum(np.linalg.norm(normal, axis=1)[:, None], 1e-14)
        dist, ids = tree.query(p, k=6)
        w = 1 / (dist**2 + (0.25 * EDGE_H) ** 2)
        e = (w * a.energy[ids]).sum(1) / w.sum(1)
        speed = gaussian_filter1d(np.clip(e / ref, 0, 4), 2, mode="wrap")
        clearance = (
            np.minimum(
                sh.distance(sh.points(p), FREE.boundary),
                sh.distance(sh.points(p), KEEP),
            )
            if not KEEP.is_empty
            else sh.distance(sh.points(p), FREE.boundary)
        )
        fade = np.clip((clearance - 0.0001) / 0.0015, 0, 1)
        rings.append((p, normal * fade[:, None], speed))

    def move(step):
        low, high = 0.0, 4.0
        best = None
        for _ in range(20):
            offset = (low + high) / 2
            paths = [p + step * n * (v - offset)[:, None] for p, n, v in rings]
            g = Polygon(paths[0], paths[1:])
            if not g.is_valid:
                g = sh.make_valid(g)
                if g.geom_type != "Polygon":
                    return None
            g = clean(g)
            if g is None or len(g.interiors) != len(a.g.interiors):
                return None
            if g.area > a.g.area:
                low = offset
            else:
                high = offset
                best = g
        if best is not None and best.area > a.g.area * 0.999:
            return best

    return move


def shape_optimize(initial, limit, report=None):
    a = initial

    def score(item):
        return item.c / initial.c + max(item.vm.max() / limit - 1, 0.0) ** 2

    for k in range(SHAPE_STEPS):
        move = trial_generator(a)
        for step in (0.00018, 0.00009, 0.000045):
            g = move(step)
            if g is None or (offset_screen(a.g) and not offset_screen(g)):
                continue
            candidate = analyze(g)
            if score(candidate) < score(a) - 1e-5:
                a = candidate
                if report:
                    report(a, k + 1)
                break
        else:
            break
    return a


def export(g, path):
    """Export the analyzed loops in mm, including all inner wires."""
    from pathlib import Path
    from tempfile import TemporaryDirectory

    path = Path(path)
    if path.exists():
        raise FileExistsError(f"Choose a new output name: {path}")
    rings = [p * 1000 for p in loops(g)]
    with TemporaryDirectory(dir=path.parent) as folder:
        tmp = Path(folder) / path.name
        if path.suffix.lower() == ".dxf":
            import ezdxf

            doc = ezdxf.new("R2010")
            doc.units = ezdxf.units.MM
            for i, p in enumerate(rings):
                layer = "HOLES" if i else "OUTLINE"
                if layer not in doc.layers:
                    doc.layers.add(layer)
                doc.modelspace().add_lwpolyline(
                    p, close=True, dxfattribs={"layer": layer}
                )
            doc.saveas(tmp)
            entities = list(ezdxf.readfile(tmp).modelspace())
            if len(entities) != len(rings) or any(
                not e.closed
                or not np.allclose(e.get_points("xy"), p, atol=1e-9, rtol=0)
                for e, p in zip(entities, rings)
            ):
                raise ValueError("DXF verification failed")
        elif path.suffix.lower() in (".step", ".stp"):
            from netgen import occ

            wires = []
            for p in rings:
                w = occ.WorkPlane().MoveTo(*p[0])
                for q in p[1:]:
                    w.LineTo(*q)
                wires.append(w.Close().Wire())
            face = occ.Face(occ.Face(wires[0]), wires)
            solid = face.Extrude(fem.THICKNESS * 1000)
            solid.WriteStep(str(tmp))
            check = occ.OCCGeometry(str(tmp)).shape
            if len(check.solids) != 1 or not np.isclose(
                check.mass, g.area * fem.THICKNESS * 1e9, rtol=1e-6
            ):
                raise ValueError("STEP volume verification failed")
        else:
            raise ValueError("Use .dxf, .step or .stp")
        tmp.replace(path)


def check_ports(a):
    # Reject lost boundary segments, even though load weights would renormalize.
    from shapely.geometry import LineString

    rings = loops(DOMAIN)
    for selector, edges in [(fem.fixed, a.b.fixed), (fem.loaded, a.b.loaded)]:
        pieces = []
        for p in rings:
            for x, y in zip(p, np.roll(p, -1, axis=0)):
                if selector(*((x + y) / 2)):
                    pieces.append(LineString([x, y]))
        required = sh.union_all(pieces)
        actual = sh.union_all(sh.linestrings(a.b.xy[edges]))
        if (
            required.is_empty
            or abs(actual.length - required.length) > 1e-7
            or sh.hausdorff_distance(actual, required) > 1e-7
        ):
            raise ValueError(
                "Lost or changed load/clamp. Split OUTLINE at port endpoints and protect ports with SOLIDS."
            )


class Review:
    def __init__(self):
        import matplotlib.pyplot as plt

        self.plt = plt
        self.fig = plt.figure(figsize=(12, 6.1), layout="constrained")
        grid = self.fig.add_gridspec(2, 2, width_ratios=[1.4, 1])
        self.ax = self.fig.add_subplot(grid[0, 0])
        self.stress = self.fig.add_subplot(grid[1, 0])
        self.table = self.fig.add_subplot(grid[:, 1])
        self.table.axis("off")
        self.fig.canvas.manager.set_window_title("Reconstructed profile")
        self.plt.show(block=False)
        self.cb = None
        self.text = self.table.text(
            0.02, 0.95, "", va="top", family="monospace", fontsize=10
        )
        self.fig.canvas.mpl_connect("key_press_event", self.toggle)

    def toggle(self, event):
        if event.key == "m" and hasattr(self, "mesh"):
            self.mesh.set_visible(not self.mesh.get_visible())
            self.fig.canvas.draw_idle()

    def display(self, a, title, lines):
        from matplotlib.collections import LineCollection

        if not self.plt.fignum_exists(self.fig.number):
            raise SystemExit
        self.ax.clear()
        self.stress.clear()
        self.ax.set_title(title, loc="left")
        for i, ring in enumerate(loops(a.g)):
            self.ax.fill(*(ring * 1000).T, color="#173d54" if not i else "white")
        xy = a.b.xy * 1000
        for edges, color in [(a.b.fixed, "#00997c"), (a.b.loaded, "#ef7040")]:
            self.ax.add_collection(
                LineCollection(xy[edges], colors=color, linewidths=2.5)
            )
        self.stress.set_title(
            "Solid von Mises stress [MPa]    ·    M toggles mesh", loc="left"
        )
        field = self.stress.tripcolor(
            *xy.T, a.b.cells, facecolors=a.vm / 1e6, cmap="inferno", vmin=0
        )
        (self.mesh,) = self.stress.triplot(
            *xy.T, a.b.cells, color="white", lw=0.25, alpha=0.65, visible=False
        )[:1]
        if self.cb is None:
            self.cb = self.fig.colorbar(field, ax=self.stress, shrink=0.8)
        else:
            self.cb.update_normal(field)
        for ax in [self.ax, self.stress]:
            ax.set(aspect="equal", ylabel="y [mm]")
            ax.margins(0.035)
        self.stress.set_xlabel("x [mm]")
        self.text.set_text("\n".join(lines))
        self.fig.canvas.draw_idle()
        self.fig.canvas.flush_events()


def run(result, shape, path, limit, c_limit):
    import warnings

    g = reconstruct(result)
    initial = analyze(g)
    check_ports(initial)
    ui = Review()
    lines = ["STATIC PLANE STRESS", "", "Stage         Area      C [mJ]   VM [MPa]"]

    def row(label, vol, c, peak):
        return f"{label:<12}{vol:7.2%} {1e3 * c:10.4f} {peak / 1e6:10.2f}"

    def data(label, a):
        return row(label, fraction(a.g), a.c, a.vm.max())

    lines.append(
        row("Density*", result.volumes[1], result.compliance, result.stress.max())
    )
    before = analyze(g, VERIFY_H, initial)
    lines.append(data("Rebuilt", before))
    ui.display(before, "Reconstructed boundary", lines)
    final = before
    coarse = initial
    if shape:

        def progress(a, k):
            ui.display(a, f"Shape iteration {k}", lines + [data("Trial mesh", a)])

        trial = shape_optimize(initial, limit, progress)
        if trial is not initial:
            check_ports(trial)
            refined = analyze(trial.g, VERIFY_H, trial)

            def merit(a):
                return a.c / before.c + max(a.vm.max() / limit - 1, 0.0) ** 2

            if merit(refined) < merit(before) and refined.vm.max() <= max(
                limit, before.vm.max()
            ):
                final, coarse = refined, trial
            else:
                lines.append("Shape trial rejected on refined mesh")
    check_ports(final)
    lines.extend(
        [
            data("Final", final),
            "",
            f"Area budget      {result.target:.2%}",
            f"Peak limit       {limit / 1e6:.2f} MPa",
            f"Compliance Δ     {final.c / before.c - 1:+.2%} vs rebuilt",
            f"Fine mesh        {final.b.mesh.ne:,} triangles",
            f"Fine / coarse    C {final.c / coarse.c - 1:+.2%}, peak {final.vm.max() / coarse.vm.max() - 1:+.1%}",
            f"Inner loops      {len(final.g.interiors)}",
        ]
    )
    lines.extend(
        [
            "",
            "* Relaxed density stress",
            f"C vs density     {final.c / result.compliance - 1:+.2%}",
        ]
    )
    if result.robust:
        lines.append(
            "Dil / nom / ero  " + " / ".join(f"{v:.1%}" for v in result.volumes)
        )
    if c_limit is not None:
        lines.append(f"C limit          {c_limit * 1000:.3f} mJ")
    stable = offset_screen(final.g)
    lines.append(
        f"±{GAUGE * 500:g} mm offsets   "
        + ("Topology retained" if stable else "Topology changed")
    )
    failures = []
    if not stable:
        failures.append("offset screen")
    if final.vm.max() > limit:
        failures.append("stress")
    if c_limit is not None and final.c > c_limit:
        failures.append("compliance")
    if fraction(final.g) > result.target + 1e-5:
        failures.append("volume")
    if failures:
        msg = "EXCEEDS LIMIT: " + ", ".join(failures)
        lines.extend(["", msg])
        warnings.warn(msg)
    else:
        lines.extend(["", "Within specified limits on this mesh"])
    lines.extend(
        [
            "",
            "Peak stresses can be mesh-sensitive.",
            "Screening only. Check real fixtures.",
        ]
    )
    if path:
        export(final.g, path)
        from pathlib import Path

        lines.extend(["", "Exported " + Path(path).name])
    ui.display(final, "Final solid profile   ·   clamp in green, load in orange", lines)
    ui.fig.review = ui
    return final
