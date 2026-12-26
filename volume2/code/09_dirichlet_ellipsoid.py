"""Starter experiment for Vol. II, Question 9 (Dirichlet 1857, Hydrodynamics):
Irrotational, non-rotating oscillations of a self-gravitating fluid ellipsoid.

Semiaxes (a, b, c) satisfy abc = 1 with Hamiltonian
    H = (1/2)*(a'^2 + b'^2 + c'^2) - int_0^inf ds / sqrt((a^2+s)(b^2+s)(c^2+s))
      = (1/2)*(a'^2 + b'^2 + c'^2) - 2 * R_F(a^2, b^2, c^2).

1. Computes axisymmetric oscillation periods T(a_0) for a = b, showing period
   growth with amplitude from the small-oscillation limit 2*pi*sqrt(15/8).
2. Integrates triaxial trajectories with DOP853 and estimates maximal finite-time
   Lyapunov exponents, comparing sampled trajectories on H < 0.
"""
import math
import sys
import numpy as np
from scipy import integrate, optimize, special

sys.stdout.reconfigure(encoding="utf-8", errors="replace")


def potential_and_grad(a, b, c):
    x, y, z = a * a, b * b, c * c
    v = -2.0 * special.elliprf(x, y, z)
    gx = (2.0 / 3.0) * a * special.elliprd(y, z, x)
    gy = (2.0 / 3.0) * b * special.elliprd(z, x, y)
    gz = (2.0 / 3.0) * c * special.elliprd(x, y, z)
    return v, gx, gy, gz


def energy(y):
    a, b, da, db = y
    c = 1.0 / (a * b)
    dc = -c * (da / a + db / b)
    v, _, _, _ = potential_and_grad(a, b, c)
    return 0.5 * (da * da + db * db + dc * dc) + v


def rhs(t, y):
    """Exact constrained Euler-Lagrange ODE for (a, b, a', b') on abc = 1."""
    a, b, da, db = y
    c = 1.0 / (a * b)
    dc = -c * (da / a + db / b)
    _, va, vb, vc = potential_and_grad(a, b, c)
    # Lagrange multiplier lambda from (a'' + va) = lam/a, etc., and d^2(log abc)/dt^2 = 0
    # a''/a + b''/b + c''/c = (da/a)^2 + (db/b)^2 + (dc/c)^2
    inv_sq = 1.0 / (a * a) + 1.0 / (b * b) + 1.0 / (c * c)
    rhs_lam = (da / a) ** 2 + (db / b) ** 2 + (dc / c) ** 2 + va / a + vb / b + vc / c
    lam = rhs_lam / inv_sq
    dda = lam / a - va
    ddb = lam / b - vb
    return [da, db, dda, ddb]


def lyapunov_estimate(a0, b0, t_end=300.0, dt=2.0, eps=1e-7):
    """Benettin renormalization estimate of the maximal Lyapunov exponent."""
    y = np.array([a0, b0, 0.0, 0.0], dtype=float)
    y_pert = y + np.array([eps, -0.5 * eps, 0.0, 0.0])
    # Project perturbation onto same energy surface by adjusting da_pert slightly if needed
    e0 = energy(y)
    d0 = np.linalg.norm(y_pert - y)
    log_sum = 0.0
    t = 0.0
    max_e_drift = 0.0
    while t < t_end:
        t_next = min(t + dt, t_end)
        sol1 = integrate.solve_ivp(rhs, (t, t_next), y, method="DOP853", rtol=1e-11, atol=1e-13)
        sol2 = integrate.solve_ivp(rhs, (t, t_next), y_pert, method="DOP853", rtol=1e-11, atol=1e-13)
        y = sol1.y[:, -1]
        y2 = sol2.y[:, -1]
        max_e_drift = max(max_e_drift, abs(energy(y) - e0))
        diff = y2 - y
        d1 = np.linalg.norm(diff)
        log_sum += math.log(d1 / d0)
        y_pert = y + (d0 / d1) * diff
        t = t_next
    return log_sum / t_end, e0, max_e_drift


def main():
    print(f"Small-oscillation period around sphere: 2*pi*sqrt(15/8) = {2*math.pi*math.sqrt(15/8):.6f}")
    print("\nAxisymmetric oscillations (a = b, c = 1/a^2, released from rest):")
    for a0 in (1.05, 1.5, 2.0, 3.0):
        e0 = potential_and_grad(a0, a0, 1.0 / (a0 * a0))[0]
        a_min = optimize.brentq(lambda a: potential_and_grad(a, a, 1.0 / (a * a))[0] - e0, 0.05, 0.999999)

        def integrand(th):
            a = 0.5 * (a0 + a_min) + 0.5 * (a0 - a_min) * math.sin(th)
            dadt = 0.5 * (a0 - a_min) * math.cos(th)
            v = potential_and_grad(a, a, 1.0 / (a * a))[0]
            return math.sqrt((1.0 + 2.0 / (a**6)) / max(1e-15, e0 - v)) * dadt

        period, _ = integrate.quad(integrand, -math.pi / 2, math.pi / 2, limit=200)
        print(f"  a0={a0:4.2f}  a_min={a_min:.4f}  H={e0:+.6f}  T={2.0*period:.4f}")

    print("\nTriaxial trajectories (released from rest at (a0, b0, 1/(a0*b0)), t in [0, 300]):")
    for a0, b0 in ((1.05, 1.02), (1.8, 1.2), (2.5, 1.4), (3.0, 1.5)):
        lam, e0, drift = lyapunov_estimate(a0, b0, t_end=300.0)
        print(f"  (a0, b0)=({a0:4.2f}, {b0:4.2f})  H={e0:+.5f}  Lyapunov~={lam:.4f}  max|dH|={drift:.2e}")


if __name__ == "__main__":
    main()
