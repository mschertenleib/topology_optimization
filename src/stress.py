"""Centroid plane-stress recovery and a relaxed local stress augmented Lagrangian."""

import ngsolve as ng
import numpy as np

import fem


class Stress:
    def __init__(self, b):
        self.b = b
        n = b.mesh.nv
        self.dofs = np.c_[b.cells, b.cells + n]
        if b.cells.shape[1] == 3:
            ref = np.array([[-1, 1, 0], [-1, 0, 1.0]])
        else:
            ref = np.array([[-1, 1, 1, -1], [-1, -1, 1, 1.0]]) / 4
        J = ref @ b.xy[b.cells]
        if np.min(np.linalg.det(J)) <= 0:
            raise ValueError("Invalid Jacobian")
        dx, dy = (np.linalg.inv(J) @ ref).transpose(1, 0, 2)
        z = np.zeros_like(dx)
        B = np.stack([np.c_[dx, z], np.c_[z, dy], np.c_[dy, dx]], axis=1)
        nu = fem.NU
        D = (
            fem.YOUNG
            / (1 - nu**2)
            * np.array([[1, nu, 0], [nu, 1, 0], [0, 0, (1 - nu) / 2]])
        )
        self.DB = D @ B
        self.mass = b.area / b.area.sum()

    def recover(self):
        u = fem.array(self.b.u.vec)[self.dofs]
        sigma = np.einsum("ijk,ik->ij", self.DB, u)
        M = sigma @ np.array([[1, -0.5, 0], [-0.5, 1, 0], [0, 0, 3.0]])
        self.vm = np.sqrt(np.sum(sigma * M, axis=1))
        self.normal = M / np.maximum(self.vm[:, None], 1e-15)
        return self.vm

    def penalty(self, rho, p, limit, lam, mu):
        # Relax stress in grey/void cells. Recheck true solid stress after reconstruction.
        b = self.b
        r = np.maximum(rho, 1e-12)
        ratio = np.sqrt(rho) * self.recover() / limit
        g = ratio - 1
        multiplier = np.maximum(0.0, lam + mu * g)
        value = self.mass @ (multiplier**2 - lam**2) / (2 * mu)
        w = self.mass * multiplier
        direct = 0.5 * w * ratio / r
        if not w.any():
            return value, direct, g
        dsdu = np.einsum("ijk,ij->ik", self.DB, self.normal)
        nodal = dsdu * (w * np.sqrt(rho) / limit)[:, None]
        rhs = b.f.CreateVector()
        fem.array(rhs)[:] = np.bincount(
            self.dofs.ravel(), nodal.ravel(), minlength=len(fem.array(rhs))
        )
        b.z.vec.data = b.inv * rhs
        mixed = ng.Integrate(b.mixed, b.mesh, element_wise=True, order=2).NumPy()
        return value, direct - p * (1 - fem.FLOOR) * rho ** (p - 1) * mixed, g
