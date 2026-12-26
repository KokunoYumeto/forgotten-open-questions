"""19_quad_torus.py: Starter experiment for Vol. II, Question 19
(Fontene 1904 & Steinitz 1922 — generic dependence of planarity equations on p x q quad tori).

1. Evaluates the Jacobian rank of the pq coplanarity determinants on p x q
   quadrilateral tori (3 <= p <= q <= 7), both at regular tori of revolution
   (always rank-deficient!) and at generic Newton-projected planar realizations.
2. Verifies Fontene's 1904 closure theorem on the 3 x 3 torus directly:
   imposing planarity on only 8 faces automatically forces the 9th face to be
   planar, matching the 3D Desargues configuration of the three parallel triangles.
Single-threaded Python (requires numpy).
"""
import sys
import numpy as np

sys.stdout.reconfigure(encoding="utf-8", errors="replace")


def residual_and_jacobian(pts, p, q):
    n = p * q
    res = np.zeros(n)
    J = np.zeros((n, 3 * n))

    def idx(i, j):
        return (i % p) * q + (j % q)

    for i in range(p):
        for j in range(q):
            f = i * q + j
            ids = (idx(i, j), idx(i + 1, j), idx(i + 1, j + 1), idx(i, j + 1))
            A, B, C, D = (pts[k] for k in ids)
            u, v, w = A - D, B - D, C - D
            res[f] = np.dot(u, np.cross(v, w))
            gA = np.cross(v, w)
            gB = np.cross(w, u)
            gC = np.cross(u, v)
            gD = -(gA + gB + gC)
            for k, g in zip(ids, (gA, gB, gC, gD)):
                J[f, 3 * k : 3 * k + 3] += g
    return res, J


def torus_of_revolution(p, q, R=3.0, r=1.0, phis=None, thetas=None):
    if phis is None:
        phis = [2.0 * np.pi * i / p for i in range(p)]
    if thetas is None:
        thetas = [2.0 * np.pi * j / q for j in range(q)]
    pts = np.zeros((p * q, 3))
    for i in range(p):
        for j in range(q):
            pts[i * q + j] = [
                (R + r * np.cos(thetas[j])) * np.cos(phis[i]),
                (R + r * np.cos(thetas[j])) * np.sin(phis[i]),
                r * np.sin(thetas[j]),
            ]
    return pts


def check_fontene_closure(rng):
    phis = [0.1, 2.3, 4.4]
    thetas = [0.2, 2.1, 4.7]
    pts = torus_of_revolution(3, 3, phis=phis, thetas=thetas) + rng.normal(0, 0.25, (9, 3))
    for _ in range(30):
        res, J = residual_and_jacobian(pts, 3, 3)
        if np.max(np.abs(res[:8])) < 1e-14:
            break
        dx, *_ = np.linalg.lstsq(J[:8], -res[:8], rcond=1e-12)
        pts = pts + dx.reshape(9, 3)
    res, _ = residual_and_jacobian(pts, 3, 3)
    print(f"Fontene 3x3 closure test (solving ONLY 8 faces): max|res[:8]|={np.max(np.abs(res[:8])):.2e}, |res[8]|={abs(res[8]):.2e}")


def main():
    rng = np.random.default_rng(2026)
    print("Planarity Jacobian rank for p x q quadrilateral tori (3 <= p <= q <= 7):")
    print(f"  {'(p,q)':>5} | {'pq':>2} | {'reg rank (def)':>14} | {'generic rank (def)':>18} | {'max |res|':>9} | {'sigma_min':>9}")
    for p in range(3, 8):
        for q in range(p, 8):
            pts_reg = torus_of_revolution(p, q)
            _, J_reg = residual_and_jacobian(pts_reg, p, q)
            rk_reg = int(np.sum(np.linalg.svd(J_reg, compute_uv=False) > 1e-9))

            phis = np.cumsum(rng.uniform(0.5, 1.5, p))
            phis = 2.0 * np.pi * phis / phis[-1]
            thetas = np.cumsum(rng.uniform(0.5, 1.5, q))
            thetas = 2.0 * np.pi * thetas / thetas[-1]
            pts = torus_of_revolution(p, q, phis=phis, thetas=thetas) + rng.normal(0, 0.12, (p * q, 3))
            for _ in range(30):
                res, J = residual_and_jacobian(pts, p, q)
                if np.max(np.abs(res)) < 1e-13:
                    break
                dx, *_ = np.linalg.lstsq(J, -res, rcond=1e-12)
                pts = pts + dx.reshape(-1, 3)
            res, J = residual_and_jacobian(pts, p, q)
            s = np.linalg.svd(J, compute_uv=False)
            rk_gen = int(np.sum(s > 1e-8))
            print(f"  ({p},{q}) | {p*q:2d} | {rk_reg:8d} ({p*q-rk_reg})   | {rk_gen:12d} ({p*q-rk_gen})   | {np.max(np.abs(res)):9.1e} | {s[-1]:9.2e}")

    print()
    check_fontene_closure(rng)


if __name__ == "__main__":
    main()
