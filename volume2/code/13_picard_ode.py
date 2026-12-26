"""13_picard_ode.py — Starter experiment for Vol. II Question 12 (Hermite 1877-1885, § XXXVII-XXXVIII).

Computes exact Frobenius indicial equations and no-logarithm algebraic conditions
around the pole u = iK' of Hermite's apparent-singularity-free doubly periodic
linear ODEs y^{(n)} + Phi_2(u) y^{(n-2)} + ... + Phi_n(u) y = 0 for n = 3 and n = 4.
Verifies Hermite's § XXXVIII third-order Picard and Mittag-Leffler types (recovering
3(alpha - 1 - k^2) + gamma^2 = 0 verbatim) and exhibits a 4th-order coupled
nonlinear accessory-constant system.
"""
import sys
import sympy as sp

sys.stdout.reconfigure(encoding='utf-8', errors='replace')


def sn_inv_sq_series(eps, k2, order=8):
    """Laurent expansion of P(eps) = k^2 sn^2(iK' + eps) = 1 / sn^2(eps)."""
    c3, c5, c7, c9 = sp.symbols('c3 c5 c7 c9')
    sn = eps + c3 * eps**3 + c5 * eps**5 + c7 * eps**7 + c9 * eps**9
    eq = sp.series(sp.diff(sn, eps)**2 - (1 - sn**2) * (1 - k2 * sn**2), eps, 0, 10).removeO()
    sol = sp.solve([eq.coeff(eps, j) for j in (2, 4, 6, 8)], [c3, c5, c7, c9], dict=True)[0]
    return sp.series(1 / sn.subs(sol)**2, eps, 0, order).removeO()


def main():
    eps, k2, rho = sp.symbols('eps k2 rho')
    P = sn_inv_sq_series(eps, k2, order=8)
    Pp = sp.diff(P, eps)
    Ppp = sp.diff(P, eps, 2)

    print("=== 1. Hermite § XXXVIII: Third-order equations (n = 3) ===")
    al, be, ga = sp.symbols('alpha beta gamma')
    # Type 1 (Picard): y''' + (alpha - 6 P) y' + beta y = 0
    ind1 = sp.factor(rho * (rho - 1) * (rho - 2) - 6 * rho)
    print(f"Picard Type 1 indicial polynomial: {ind1}  (roots: -1, 0, 4)")
    d = sp.symbols('d1:7')
    y1 = 1 / eps + d[0] + d[1] * eps + d[2] * eps**2 + d[3] * eps**3 + d[4] * eps**4
    L1 = sp.series(sp.diff(y1, eps, 3) + (al - 6 * P) * sp.diff(y1, eps) + be * y1, eps, 0, 2).removeO()
    # Solve non-resonant coefficients d1..d4; check resonances at rho=0 (eps^-3) and rho=4 (eps^1)
    r0 = sp.simplify(L1.coeff(eps, -3))
    s_d2 = sp.solve(L1.coeff(eps, -2), d[1])[0]
    s_d3 = sp.solve(L1.coeff(eps, -1).subs(d[1], s_d2), d[2])[0]
    s_d4 = sp.solve(L1.coeff(eps, 0).subs({d[1]: s_d2, d[2]: s_d3}), d[3])[0]
    r4 = sp.simplify(L1.coeff(eps, 1).subs({d[1]: s_d2, d[2]: s_d3, d[3]: s_d4}))
    print(f"  Type 1 no-log residuals at rho=0 and rho=4: {r0}, {r4} (identically 0; alpha, beta both free!)")

    # Type 2 (Mittag-Leffler): y''' + (alpha - 3 P) y' + (beta + gamma P - (3/2) P') y = 0
    ind2 = sp.factor(rho * (rho - 1) * (rho - 2) - 3 * rho + 3)
    print(f"Mittag-Leffler Type 2 indicial polynomial: {ind2}  (roots: -1, 1, 3)")
    L2 = sp.series(sp.diff(y1, eps, 3) + (al - 3 * P) * sp.diff(y1, eps) +
                   (be + ga * P - sp.Rational(3, 2) * Pp) * y1, eps, 0, 1).removeO()
    sd1 = sp.solve(L2.coeff(eps, -3), d[0])[0]
    nolog_t2_1 = sp.factor(L2.coeff(eps, -2).subs(d[0], sd1))
    sd3 = sp.solve(L2.coeff(eps, -1).subs(d[0], sd1), d[2])[0]
    nolog_t2_3 = sp.factor(L2.coeff(eps, 0).subs({d[0]: sd1, d[2]: sd3}))
    print(f"  Type 2 no-log condition at rho=1: {nolog_t2_1} = 0  <=>  3(alpha - 1 - k^2) + gamma^2 = 0")
    print(f"  Type 2 no-log residual at rho=3:  {nolog_t2_3} (automatically 0 on the parabola!)")

    print("\n=== 2. Fourth-order Lamé-type equation (Hermite § XXXVIII, eq. D; roots {-1, 1, 2, 4}) ===")
    # Hermite § XXXVII p. 176 form:
    # y^{(4)} + (a0 + a1 P) y'' + (b0 + b1 P + b2 P') y' + (g0 + g1 P + g2 P' + g3 P'') y = 0
    # Indicial poly: rho(rho-1)(rho-2)(rho-3) + a1*rho(rho-1) - 2*b2*rho + 6*g3 = 0
    # Match (rho+1)(rho-1)(rho-2)(rho-4) = rho^4 - 6 rho^3 + 7 rho^2 + 6 rho - 8:
    # rho(rho-1)(rho-2)(rho-3) = rho^4 - 6 rho^3 + 11 rho^2 - 6 rho
    # Difference: -4 rho^2 + 12 rho - 8 = a1*(rho^2 - rho) - 2*b2*rho + 6*g3
    # => a1 = -4, -a1 - 2*b2 = 12 => b2 = -4, 6*g3 = -8 => g3 = -4/3!
    a0, b0, b1, g0, g1, g2 = sp.symbols('a0 b0 b1 g0 g1 g2')
    ind4 = sp.factor(rho * (rho - 1) * (rho - 2) * (rho - 3) - 4 * rho * (rho - 1) + 8 * rho - 8)
    print(f"Indicial polynomial (a1=-4, b2=-4, g3=-4/3): {ind4}")
    # Expand L4(y) for y = eps^-1 + d1 + d2 eps + d3 eps^2 + d4 eps^3 + d5 eps^4 + d6 eps^5
    y4 = 1 / eps + d[0] + d[1] * eps + d[2] * eps**2 + d[3] * eps**3 + d[4] * eps**4 + d[5] * eps**5
    L4 = sp.series(
        sp.diff(y4, eps, 4)
        + (a0 - 4 * P) * sp.diff(y4, eps, 2)
        + (b0 + b1 * P - 4 * Pp) * sp.diff(y4, eps)
        + (g0 + g1 * P + g2 * Pp - sp.Rational(4, 3) * Ppp) * y4,
        eps, 0, 1
    ).removeO()
    # Non-resonant at eps^-4 (gives d1); resonant at eps^-3 (rho=1) and eps^-2 (rho=2); non-res at eps^-1 (gives d4); res at eps^0 (rho=4)!
    s1 = sp.solve(L4.coeff(eps, -4), d[0])[0]
    res_rho1 = sp.factor(L4.coeff(eps, -3).subs(d[0], s1))
    res_rho2 = sp.expand(L4.coeff(eps, -2).subs(d[0], s1))
    # For a full fundamental system free of logs, the coefficient of free d2 in res_rho2 must also vanish!
    c_d2_in_rho2 = sp.factor(res_rho2.coeff(d[1]))
    c_0_in_rho2 = sp.factor(res_rho2.subs(d[1], 0))
    print(f"  d1 = {sp.factor(s1)}")
    print(f"  No-log at rho=1 (eps^-3): {res_rho1} = 0")
    print(f"  No-log at rho=2 (coeff of free d2): {c_d2_in_rho2} = 0")
    print(f"  No-log at rho=2 (const term):       {c_0_in_rho2} = 0")
    # Solve the general rho=1 and rho=2 conditions (keeping g2 != 0!) and check rho=4:
    s_b1 = 2 * g2
    s_g1 = sp.solve(res_rho1.subs(b1, s_b1), g1)[0]
    s_b0 = sp.solve(c_0_in_rho2.subs({b1: s_b1, g1: s_g1}), b0)[0]
    sub_gen = {b1: s_b1, g1: s_g1, b0: s_b0}
    s4 = sp.solve(L4.coeff(eps, -1).subs(d[0], s1).subs(sub_gen), d[3])[0]
    res_rho4 = sp.factor(L4.coeff(eps, 0).subs({d[0]: s1, d[3]: s4}).subs(sub_gen))
    print(f"  General solution of rho=1,2: b1 = {s_b1}, g1 = {sp.factor(s_g1)}, b0 = {sp.factor(s_b0)}")
    print(f"  No-log at rho=4 (general g2): {res_rho4} = 0")
    # Verify exact match with Hermite § XXXVIII eq. D (p. 77 / p. 178):
    # alpha=a0, beta=b0, gamma=b1, eps_H=g1 + (16/3)*(1+k^2)
    eps_H = s_g1 + sp.Rational(16, 3) * (1 + k2)
    assert sp.simplify(8 * a0 - 32 * (1 + k2) + 4 * eps_H + s_b1**2) == 0
    assert sp.simplify(4 * s_b0 + s_b1 * (eps_H - 4 * (1 + k2))) == 0
    print("  Confirmed exact match with Hermite § XXXVIII eq. D (Mittag-Leffler) conditions.")


if __name__ == '__main__':
    main()
