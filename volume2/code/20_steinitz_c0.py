"""20_steinitz_c0.py: Starter experiment for Vol. II, Question 20
(Steinitz 1928 — sharp constant c_0 in F^3 r >= c_0 V^2 s for 3D convex bodies).

Computes I(K) = F^3 r / (V^2 s) for:
  1. Ball: 18 pi (~ 56.55)
  2. Long circular cylinder: 8 pi (~ 25.13)
  3. Optimal long stadium cylinder (rect 2 x pi/2): 27 pi / 4 (~ 21.21)
  4. Long tapered stadium-lens with both (rho, w) concave (~ 19.49)
  5. Exact 5-slice convex hull with concave rho(t) = min(1, (1-|t|)/(1-a)) and
     linear half-width b(t) = rho(t) + w(t)/2 = b_0 (1 - |t|), reaching
     ~ 18.7377 (= 5.9644 pi) as L -> inf, verified directly by 3D ConvexHull at L = 100.
Single-threaded Python (requires numpy and scipy).
"""
import math
import sys
import numpy as np
from scipy.optimize import minimize
from scipy.spatial import ConvexHull

sys.stdout.reconfigure(encoding="utf-8", errors="replace")


def long_stadium_concave_w(a, w0):
    """Asymptotic I(K) for rho = min(1, (1-t)/(1-a)), w = w0*(1-t) on [0, 1]."""
    # P(t) = 2 pi rho + 2 w, A(t) = pi rho^2 + 2 rho w
    P1 = 2.0 * math.pi * a + w0 * (2.0 * a - a * a)
    A1 = math.pi * a + w0 * (2.0 * a - a * a)
    P2 = (1.0 - a) * (math.pi + w0 * (1.0 - a))
    A2 = ((1.0 - a) / 3.0) * (math.pi + 2.0 * w0 * (1.0 - a))
    return (P1 + P2) ** 3 / (A1 + A2) ** 2


def long_stadium_linear_b(a, b0):
    """Asymptotic I(K) for rho = min(1, (1-t)/(1-a)), b = rho + w/2 = b0*(1-t).
    Exact 3D convexity holds iff b0*(1 - a) >= 1 (so w = 2*(b - rho) >= 0 everywhere)."""
    P1 = (2.0 * math.pi - 4.0) * a + 2.0 * b0 * (2.0 * a - a * a)
    A1 = (math.pi - 4.0) * a + 2.0 * b0 * (2.0 * a - a * a)
    c = b0 * (1.0 - a) - 1.0
    P2 = (1.0 - a) * (math.pi + 2.0 * c)
    A2 = ((1.0 - a) / 3.0) * (math.pi + 4.0 * c)
    return (P1 + P2) ** 3 / (A1 + A2) ** 2


def verify_finite_convex_hull(a, b0, L=100.0, M=128):
    """Polygonal approximation of the 5-slice tapered stadium body at finite length L."""
    pts = [(0.0, 0.0, -L / 2.0), (0.0, 0.0, L / 2.0)]
    for t in (-a, 0.0, a):
        r = 1.0
        w = 2.0 * (b0 * (1.0 - abs(t)) - 1.0)
        z = (L / 2.0) * t
        for k in range(M):
            th = -math.pi / 2.0 + math.pi * k / (M - 1)
            pts.append((w / 2.0 + r * math.cos(th), r * math.sin(th), z))
            pts.append((-w / 2.0 - r * math.cos(th), r * math.sin(th), z))
    pts = np.array(pts)
    hull = ConvexHull(pts)
    F = hull.area
    V = hull.volume
    r_in = float(np.min(-hull.equations[:, 3]))
    hv = pts[hull.vertices]
    s = max(float(np.max(np.linalg.norm(hv[i:] - hv[i], axis=1))) for i in range(len(hv)))
    return F**3 * r_in / (V**2 * s), F, V, r_in, s


def main():
    print("Benchmark values of I(K) = F^3 r / (V^2 s):")
    print(f"  Steinitz (1928) lower bound:        1/512    = {1/512:.6f}")
    print(f"  Ball:                               18 pi    = {18*math.pi:.6f}")
    print(f"  Long circular cylinder:             8 pi     = {8*math.pi:.6f}")
    print(f"  Optimal long stadium cylinder:      27 pi/4  = {27*math.pi/4:.6f}")

    res_w = minimize(
        lambda x: long_stadium_concave_w(x[0], x[1]) if (0.0 < x[0] < 0.999 and x[1] > 0) else 1e9,
        [0.53, 2.63],
        method="Nelder-Mead",
        options={"xatol": 1e-12, "fatol": 1e-12},
    )
    print(
        f"  Tapered stadium (rho, w concave):   {res_w.fun/math.pi:.4f} pi = {res_w.fun:.6f}"
        f"  (a={res_w.x[0]:.4f}, w0={res_w.x[1]:.4f})"
    )

    res_b = minimize(
        lambda x: long_stadium_linear_b(x[0], x[1]) if (0.0 < x[0] < 0.999 and x[1] * (1.0 - x[0]) >= 1.0) else 1e9,
        [0.55, 2.74],
        method="Nelder-Mead",
        options={"xatol": 1e-12, "fatol": 1e-12},
    )
    a_opt, b0_opt = res_b.x
    print(
        f"  Tapered stadium (rho, b concave):   {res_b.fun/math.pi:.4f} pi = {res_b.fun:.6f}"
        f"  (a={a_opt:.4f}, b0={b0_opt:.4f})"
    )

    val, F, V, r_in, s = verify_finite_convex_hull(a_opt, b0_opt, L=100.0, M=128)
    print(
        f"\nPolygonal 3D ConvexHull check at L=100 (M=128):"
        f"\n  F={F:.4f}, V={V:.4f}, r={r_in:.6f}, s={s:.6f} -> I(K) = {val:.6f}"
    )


if __name__ == "__main__":
    main()
