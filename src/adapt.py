"""Rebuild around current interfaces, with up to four levels of local refinement."""

import numpy as np
from matplotlib.tri import Triangulation
from scipy.spatial import cKDTree

import fem

BULK_H = 0.0035
MAX_DEPTH = 4
CORNERS = np.array([[0, 0], [1, 0], [1, 1], [0, 1]])


def interface(b, rho):
    # Split only the *edge records* at hanging nodes to make neighboring
    # cells comparable. The actual finite elements remain square.
    edges = np.stack([b.cells, np.roll(b.cells, -1, axis=1)], axis=-1).reshape(-1, 2)
    ids = np.repeat(np.arange(len(b.cells)), b.cells.shape[1])
    edges.sort(axis=1)
    hanging = getattr(b, "hanging", ())
    if len(hanging):
        m, a, c = hanging.T
        keys = edges[:, 0] * b.mesh.nv + edges[:, 1]
        order = keys.argsort()
        coarse = order[np.searchsorted(keys[order], a * b.mesh.nv + c)]
        edges[coarse] = np.sort(np.c_[a, m], axis=1)
        edges = np.vstack([edges, np.sort(np.c_[m, c], axis=1)])
        ids = np.r_[ids, ids[coarse]]
    keys = edges[:, 0] * b.mesh.nv + edges[:, 1]
    order = keys.argsort()
    pair = np.flatnonzero(np.diff(keys[order]) == 0)
    i, j = order[pair], order[pair + 1]
    left, right = rho[ids[i]], rho[ids[j]]
    cut = ((left >= 0.5) != (right >= 0.5)) | (abs(left - right) > 0.32)
    ports = b.xy[np.unique(np.r_[b.fixed, b.loaded])]
    return np.vstack((b.xy[edges[i[cut]]].mean(1), ports))


def grid_mesh(base, points, h, depth):
    """Build a balanced quadtree on the original clipped square domain."""
    origin = base.xy.min(0)
    tree = cKDTree(points)
    cells = np.rint((base.center - origin) / h - 0.5).astype(int)
    # Choose refinement sites top down, then propagate each fine split
    # to the parents of its edge neighbors to enforce 2:1 balance.
    split = []
    for level in range(depth):
        size = h / (1 << level)
        near = tree.query(origin + (cells + 0.5) * size)[0] <= 1.05 * size
        cells = cells[near]
        split.append(set(map(tuple, cells)))
        cells = (cells[:, None] * 2 + CORNERS).reshape(-1, 2)
    for level in range(depth - 1, 0, -1):
        indices = np.array(list(split[level]), dtype=int).reshape(-1, 2)
        neighbors = indices[:, None] + np.array(
            [[0, 0], [1, 0], [0, 1], [-1, 0], [0, -1]]
        )
        split[level - 1].update(map(tuple, neighbors.reshape(-1, 2) // 2))
    cells = np.rint((base.center - origin) / h - 0.5).astype(int)
    leaves = []
    for level, marked in enumerate(split):
        refine = np.fromiter((tuple(k) in marked for k in cells), bool, len(cells))
        leaves.append((cells[~refine, None] + CORNERS) * (1 << (depth - level)))
        cells = (cells[refine, None] * 2 + CORNERS).reshape(-1, 2)
    leaves.append(cells[:, None] + CORNERS)
    coords, ids = np.unique(
        np.concatenate(leaves).reshape(-1, 2), axis=0, return_inverse=True
    )
    return fem.quads(origin + coords * h / (1 << depth), ids.reshape(-1, 4))


def intervals(b, origin, h):
    """Morton intervals: descendants of a square form one contiguous range."""
    ij = np.rint((b.xy[b.cells].min(1) - origin) * (1 << MAX_DEPTH) / h).astype(
        np.int64
    )
    start = np.zeros(len(ij), dtype=np.int64)
    for k in range(int(ij.max()).bit_length()):
        start |= ((ij[:, 0] >> k) & 1) << (2 * k)
        start |= ((ij[:, 1] >> k) & 1) << (2 * k + 1)
    length = np.rint(b.area * (4**MAX_DEPTH) / h**2).astype(np.int64)
    return start, length


def transfer(old, new, x, origin, h):
    # Every overlap is exactly the smaller cell. Integrate the old field
    # over the ordered intervals without rasterizing the finest grid.
    a, n = intervals(old, origin, h)
    b, m = intervals(new, origin, h)
    order = a.argsort()
    a, n, x = a[order], n[order], x[order]
    integral = np.r_[0.0, np.cumsum(n * x)]

    def primitive(p):
        i = np.searchsorted(a, p, side="right") - 1
        return integral[i] + x[i] * np.minimum(n[i], p - a[i])

    return np.clip((primitive(b + m) - primitive(b)) / m, 0.0, 1.0)


def remesh(base, b, x, rho, grid, h, depth=1):
    if not 1 <= depth <= MAX_DEPTH:
        raise ValueError("Invalid refinement depth")
    points = interface(b, rho)
    if grid:
        mesh = grid_mesh(base, points, h, depth)
        new = fem.Body(
            mesh, fem.THICKNESS, fem.fixed, fem.loaded, fem.FORCE, hanging=True
        )
        return new, transfer(b, new, x, base.xy.min(0), h)
    size = BULK_H / (1 << depth)
    new = fem.bracket(BULK_H, False, ((a, c, size) for a, c in points))
    tri = Triangulation(*b.xy.T, b.cells)
    poly = new.xy[new.cells]
    samples = np.concatenate(
        [
            new.center[:, None],
            0.75 * poly + 0.25 * new.center[:, None],
            0.4 * (poly + np.roll(poly, 1, axis=1)) + 0.2 * new.center[:, None],
        ],
        axis=1,
    )
    old = tri.get_trifinder()(*np.moveaxis(samples, -1, 0))
    if (old < 0).any():
        raise ValueError("Mesh transfer outside original domain")
    return new, x[old].mean(1)
