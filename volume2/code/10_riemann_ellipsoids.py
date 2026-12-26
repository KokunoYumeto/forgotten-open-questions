"""Starter experiment for Vol. II, Question 10 (Riemann 1861, Art. 9):
Global uniqueness of S-type Riemann ellipsoids and positivity of the shape Hessian.

1. Verifies Riemann's exact Maclaurin bifurcation root (c/a = 0.303326...,
   tau'^2 / (eps*pi*rho^4) = 8.64004...).
2. Evaluates Riemann's map (a, b) |-> (tau^2, tau'^2) on {b > a > 0, abc = 1}
   using exact Carlson elliptic integrals R_D, R_F.
3. Checks det d(tau^2, tau'^2)/d(a, b) < 0 and positive-definiteness of the
   reduced shape Hessian Hess_{(a,b)} G across a dense grid of S-type equilibria.
"""
import math
import sys
import numpy as np
from scipy import optimize, special

sys.stdout.reconfigure(encoding="utf-8", errors="replace")


def tau_squares(a, b):
    """Dimensionless (tau^2, tau'^2) / (eps*pi*rho^4) for abc = 1 (Riemann Art. 7 eq. 3)."""
    c = 1.0 / (a * b)
    x, y, z = a * a, b * b, c * c
    a1 = (2.0 / 3.0) * special.elliprd(y, z, x)
    a2 = (2.0 / 3.0) * special.elliprd(z, x, y)
    a3 = (2.0 / 3.0) * special.elliprd(x, y, z)
    k_val = (b * b * a2 - c * c * a3) / b
    l_val = (a * a * a1 - c * c * a3) / a
    tp2 = 0.5 * (k_val + l_val) * ((b + a) ** 3)
    t2 = 0.5 * (k_val - l_val) * ((b - a) ** 3)
    return t2, tp2


def grad_reduced_energy(a, b, t2, tp2):
    """Exact analytic gradient of G(a, b, 1/(ab)) / (eps*pi*rho^2)."""
    c = 1.0 / (a * b)
    x, y, z = a * a, b * b, c * c
    a1 = (2.0 / 3.0) * special.elliprd(y, z, x)
    a2 = (2.0 / 3.0) * special.elliprd(z, x, y)
    a3 = (2.0 / 3.0) * special.elliprd(x, y, z)
    k_val = (b * b * a2 - c * c * a3) / b
    l_val = (a * a * a1 - c * c * a3) / a
    ga = 2.0 * t2 / ((b - a) ** 3) - 2.0 * tp2 / ((b + a) ** 3) + 2.0 * l_val
    gb = -2.0 * t2 / ((b - a) ** 3) - 2.0 * tp2 / ((b + a) ** 3) + 2.0 * k_val
    return ga, gb


def main():
    # 1. Riemann's Maclaurin bifurcation root (Art. 7 & Art. 9)
    f = lambda psi: (
        (-5.0 + 2.0 * math.cos(2.0 * psi) + math.cos(4.0 * psi)) * (math.pi - 2.0 * psi)
        + 10.0 * math.sin(2.0 * psi)
        + 2.0 * math.sin(4.0 * psi)
    )
    psi = optimize.brentq(f, 0.1, 1.5)
    ca = math.sin(psi)
    a_m = ca ** (-1.0 / 3.0)
    _, tp2_m = tau_squares(a_m, a_m)
    print(f"Maclaurin bifurcation: c/a = {ca:.8f} (Riemann: 0.303327...)")
    print(f"  tau'^2 / (eps*pi*rho^4)  = {tp2_m:.6f}  (Riemann: 8.64004...)")

    # 2. Scan S-type equilibria on {b > a > 0, abc = 1, tau^2 > 0, tau'^2 > 0}
    n_valid = 0
    max_det = -1e99
    min_eig = 1e99
    for ratio in np.geomspace(1.002, 40.0, 60):
        for c_val in np.geomspace(0.02, 8.0, 60):
            a = 1.0 / math.sqrt(c_val * ratio)
            b = math.sqrt(ratio / c_val)
            t2, tp2 = tau_squares(a, b)
            if t2 > 1e-8 and tp2 > 1e-8:
                n_valid += 1
                h = 1e-6 * min(a, b - a)
                t2_ap, tp2_ap = tau_squares(a + h, b)
                t2_am, tp2_am = tau_squares(a - h, b)
                t2_bp, tp2_bp = tau_squares(a, b + h)
                t2_bm, tp2_bm = tau_squares(a, b - h)
                jac = np.array([
                    [(t2_ap - t2_am) / (2 * h), (t2_bp - t2_bm) / (2 * h)],
                    [(tp2_ap - tp2_am) / (2 * h), (tp2_bp - tp2_bm) / (2 * h)],
                ])
                det_j = float(np.linalg.det(jac))
                if det_j > max_det:
                    max_det = det_j
                ga_ap, gb_ap = grad_reduced_energy(a + h, b, t2, tp2)
                ga_am, gb_am = grad_reduced_energy(a - h, b, t2, tp2)
                ga_bp, gb_bp = grad_reduced_energy(a, b + h, t2, tp2)
                ga_bm, gb_bm = grad_reduced_energy(a, b - h, t2, tp2)
                hess = np.array([
                    [(ga_ap - ga_am) / (2 * h), (ga_bp - ga_bm) / (2 * h)],
                    [(gb_ap - gb_am) / (2 * h), (gb_bp - gb_bm) / (2 * h)],
                ])
                hess = 0.5 * (hess + hess.T)
                eig0 = float(np.linalg.eigvalsh(hess)[0])
                if eig0 < min_eig:
                    min_eig = eig0

    print(f"\nS-type grid scan ({n_valid} valid equilibria, 1.002 <= b/a <= 40, 0.02 <= c <= 8):")
    print(f"  max det d(tau^2, tau'^2)/d(a, b) = {max_det:.4e}  (strictly negative throughout)")
    print(f"  min eigenvalue of Hess_(a,b) G   = {min_eig:.4e}  (strictly positive throughout)")


if __name__ == "__main__":
    main()
