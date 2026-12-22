"""Shared area-weighted cone, mesh mirroring and smooth Heaviside projection."""

import numpy as np
from scipy.sparse import vstack
from scipy.spatial import cKDTree


def weights(query, tree, area, radius):
    W = (
        cKDTree(query)
        .sparse_distance_matrix(tree, radius, output_type="coo_matrix")
        .tocsr()
    )
    W.data = (radius - W.data) * area[W.indices]
    return W


def padded_mass(b, tree, R, mass):
    """Kumar & Fernández, Eqs. 4–7. Reflect query points instead of sources
    (identical distances). Virtual elements contribute only to the denominator.
    """
    a, z = b.xy[b.boundary].transpose(1, 0, 2)
    edge = z - a
    length = np.linalg.norm(edge, axis=1)
    u = edge / length[:, None]
    # Nearby finite segments, including a possible vertex inside the disk.
    pairs = tree.sparse_distance_matrix(
        cKDTree((a + z) / 2), R + length.max() / 2, output_type="coo_matrix"
    )
    i, j = pairs.row, pairs.col
    d = b.center[i] - a[j]
    t = (d * u[j]).sum(1)
    delta = d - t[:, None] * u[j]
    inside = (t >= -1e-10) & (t <= length[j] + 1e-10)
    close = np.linalg.norm(d - np.clip(t, 0, length[j])[:, None] * u[j], axis=1) < R
    if not close.any():
        return
    # Coalesce collinear mesh edges by the location of their reflected point.
    keys = np.column_stack((i[close], np.round(delta[close] / R, 9)))
    _, first, inv = np.unique(keys, axis=0, return_index=True, return_inverse=True)
    i, delta = i[close][first], delta[close][first]
    valid = np.zeros(len(i), bool)
    np.logical_or.at(valid, inv.ravel(), inside[close])
    count = np.bincount(i, minlength=len(mass))
    fallback = count > 2
    fallback[i[~valid]] = True
    # A convex right angle needs the diagonal image as well.
    k = np.flatnonzero((count[i] == 2) & (np.r_[True, i[1:] != i[:-1]]))
    dot = (delta[k] * delta[k + 1]).sum(1)
    fallback[i[k[np.abs(dot) > 1e-9 * R**2]]] = True
    rows = np.r_[i, i[k]]
    images = b.center[rows] - 2 * np.vstack((delta, delta[k] + delta[k + 1]))
    use = ~fallback[rows]
    extra = weights(images[use], tree, b.area, R).sum(1).A1
    np.add.at(mass, rows[use], extra)
    # Approximate volume on curved, non-orthogonal or ambiguous neighborhoods.
    # Clamp against quadrature overshoot so filtered values stay in [0,1].
    mass[fallback] = np.maximum(mass[fallback], np.pi * R**3 / 3)


def cone(b, radius):
    if radius <= 0:
        raise ValueError("Filter radius must be positive")
    tree = cKDTree(b.center)
    H = vstack(
        [
            weights(b.center[i : i + 4096], tree, b.area, radius)
            for i in range(0, len(b.area), 4096)
        ],
        format="csr",
    )
    mass = H.sum(1).A1
    padded_mass(b, tree, radius, mass)
    H.data /= np.repeat(mass, np.diff(H.indptr))
    return H


def parameters(robust, radius, wall, gap, offset=0.25):
    if not robust:
        return radius, (0.5,)
    if min(wall, gap) <= 0:
        raise ValueError("Feature widths must be positive")
    if not 0 < offset <= 0.25:
        raise ValueError("Expected 0 < threshold offset <= 0.25")
    R = max(wall, gap) / np.sqrt(4 * offset)
    # Trillet et al., Table 1, full widths and nominal threshold 1/2.
    return R, (0.5 - (gap / (2 * R)) ** 2, 0.5, 0.5 + (wall / (2 * R)) ** 2)


def project(t, beta, eta, active, solid):
    a = np.tanh(beta * eta)
    z = np.tanh(beta * (t - eta))
    norm = a + np.tanh(beta * (1 - eta))
    rho = (a + z) / norm
    rho[~active] = solid[~active]
    return rho, active * (beta / norm) * (1 - z * z)
