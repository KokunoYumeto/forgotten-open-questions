"""Starter experiment for Vol. II, Question 8 (Riemann 1855, Nobili's rings):
Streamline curvature in the axisymmetric slab 0 < z < beta, 0 < r < c.

1. Evaluates the signed streamline curvature kappa(r, z) in the open slab
   (c = inf, alpha = beta = 1 and alpha = 0.5, beta = 1) using Riemann's
   modified-Bessel series, checking positivity across interior grid points.
2. Verifies the exact 3D half-space (beta = inf) factorization
   K / r^4 = 24*x*(y^2 + 1) / (alpha^8 * (x - y)^6 * (x + y)^6) > 0.
3. Verifies the explicit 4-jet counterexample to the naive elliptic minimum
   principle for v_rr - (1/r)*v_r + v_zz = 0 at (r, z) = (1, 0).
"""
import math
import sys
import numpy as np
from scipy import special

sys.stdout.reconfigure(encoding="utf-8", errors="replace")


def slab_curvature(r, z, alpha=1.0, beta=1.0, n_terms=120):
    """Exact Riemann Bessel-series evaluation of v and streamline curvature kappa."""
    vr = vz = vrr = vrz = vzz = 0.0
    for n in range(1, 2 * n_terms, 2):
        k = n * math.pi / (2.0 * beta)
        kr = k * r
        if kr > 50.0:
            break
        fac = -(4.0 / beta) * math.sin(k * alpha)
        c_z = math.cos(k * z)
        s_z = math.sin(k * z)
        k0 = special.k0(kr)
        k1 = special.k1(kr)
        vr += fac * (-k * r * k0) * c_z
        vz += fac * (r * k1) * (-k * s_z)
        vrr += fac * (-k * k0 + k * k * r * k1) * c_z
        vrz += fac * (-k * r * k0) * (-k * s_z)
        vzz += fac * (r * k1) * (-k * k * c_z)
    k_num = vrr * vz * vz - 2.0 * vrz * vr * vz + vzz * vr * vr
    kappa = k_num / ((vr * vr + vz * vz) ** 1.5)
    pde_res = abs(vrr - vr / r + vzz)
    return kappa, pde_res


def check_3d_halfspace():
    """Verify K / r^4 = 24*x*(y^2 + 1) / (alpha^8 * (x - y)^6 * (x + y)^6) > 0."""
    def v_half(r, z, alpha):
        r1 = math.hypot(r, z - alpha)
        r2 = math.hypot(r, z + alpha)
        return 2.0 + (z - alpha) / r1 - (z + alpha) / r2

    h = 1e-5
    max_rel_err = 0.0
    for alpha, x, y in [(1.0, 1.5, 0.3), (1.3, 2.2, 0.4), (0.8, 3.0, 0.7), (0.5, 1.4, 0.6)]:
        r = alpha * math.sqrt((x * x - 1.0) * (1.0 - y * y))
        z = alpha * x * y
        vr = (v_half(r + h, z, alpha) - v_half(r - h, z, alpha)) / (2 * h)
        vz = (v_half(r, z + h, alpha) - v_half(r, z - h, alpha)) / (2 * h)
        vrr = (v_half(r + h, z, alpha) - 2 * v_half(r, z, alpha) + v_half(r - h, z, alpha)) / (h * h)
        vzz = (v_half(r, z + h, alpha) - 2 * v_half(r, z, alpha) + v_half(r, z - h, alpha)) / (h * h)
        vrz = (
            v_half(r + h, z + h, alpha) - v_half(r + h, z - h, alpha)
            - v_half(r - h, z + h, alpha) + v_half(r - h, z - h, alpha)
        ) / (4 * h * h)
        k_num = vrr * vz * vz - 2.0 * vrz * vr * vz + vzz * vr * vr
        exact = 24.0 * x * (y * y + 1.0) / ((alpha ** 8) * ((x - y) ** 6) * ((x + y) ** 6))
        rel = abs((k_num / (r ** 4)) / exact - 1.0)
        max_rel_err = max(max_rel_err, rel)
    print(f"3D half-space factorization check (4 pts, alpha in {{0.5, 0.8, 1.0, 1.3}}): max rel err = {max_rel_err:.2e}")


def check_4jet_minimum_principle():
    """Verify K(1,0) = 0, grad K = 0, Hess(K) = I_2 > 0 for the explicit 4-jet."""
    # Cauchy data on r = 1: v(1, z) = z^4 / 24, v_r(1, z) = 1 + z + z^2 + z^3
    # Solving (1 + dr)*(v_rr + v_zz) - v_r = 0 up to degree 4 yields:
    def v_jet(dr, dz):
        return (
            dr + dr * dz + dr * dz**2 + dr * dz**3
            + 0.5 * dr**2 + 0.5 * dr**2 * dz + 0.25 * dr**2 * dz**2
            - (1.0 / 3.0) * dr**3 - dr**3 * dz
            - 0.125 * dr**4 + (1.0 / 24.0) * dz**4
        )

    def k_num_jet(dr, dz):
        vr = 1 + dz + dz**2 + dz**3 + dr * (1 + dz + 0.5 * dz**2) - dr**2 * (1 + 3 * dz) - 0.5 * dr**3
        vz = dr * (1 + 2 * dz + 3 * dz**2) + dr**2 * (0.5 + 0.5 * dz) - dr**3 + (1.0 / 6.0) * dz**3
        vrr = 1 + dz + 0.5 * dz**2 - 2 * dr * (1 + 3 * dz) - 1.5 * dr**2
        vrz = 1 + 2 * dz + 3 * dz**2 + dr * (1 + dz) - 3 * dr**2
        vzz = dr * (2 + 6 * dz) + 0.5 * dr**2 + 0.5 * dz**2
        return vrr * vz * vz - 2.0 * vrz * vr * vz + vzz * vr * vr

    thetas = np.linspace(0.0, 2.0 * math.pi, 360, endpoint=False)
    rho = 0.01
    vals = [k_num_jet(rho * math.cos(t), rho * math.sin(t)) for t in thetas]
    print(f"4-jet check at (1, 0): K(1, 0) = {k_num_jet(0.0, 0.0):.1f}")
    print(f"  On circle radius {rho}: min K = {min(vals):.6e}, max K = {max(vals):.6e}  (theory: 0.5*rho^2 = {0.5*rho*rho:.6e})")


def main():
    for alpha in (1.0, 0.5):
        rs = np.linspace(0.05, 4.0, 50)
        zs = np.linspace(0.02, 0.98, 40)
        kmin = 1e9
        rmax = 0.0
        for r in rs:
            for z in zs:
                kap, res = slab_curvature(r, z, alpha=alpha, beta=1.0)
                if kap < kmin:
                    kmin = kap
                if res > rmax:
                    rmax = res
        print(f"Open slab (alpha={alpha}, beta=1.0, {len(rs)*len(zs)} pts): min kappa = {kmin:.6e}, max PDE res = {rmax:.2e}")

    check_3d_halfspace()
    check_4jet_minimum_principle()


if __name__ == "__main__":
    main()
