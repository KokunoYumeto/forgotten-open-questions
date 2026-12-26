"""14_bezoutiant.py — Starter experiment for Vol. II Question 13 (Weber 1895, Vol. I § 84).

Verifies Weber's cubic syzygy (yielding 6 det B <= B_11^3 for monic cubics),
verifies Weber's quartic Bezoutiant B_4 (including the editorial 1/4 factor on det B_4)
and shows how Weber's identity (reader p. 184) gives an explicit certificate
forbidding nu = 3 for depressed quartics, and builds the general 4x4 self-Bezoutiant
B_5(f) for depressed quintics to sample realized vs forbidden inertia (pi, nu).
"""
import sys
import random
import sympy as sp

sys.stdout.reconfigure(encoding='utf-8', errors='replace')


def weber_bezoutiant(f_poly, x):
    """Compute Weber's (n-1)x(n-1) self-Bezoutiant B(f) from g(x) = n*f(x) - x*f'(x)
    and f'(x), ordered from highest power n-2 down to 0."""
    y = sp.Symbol('_y')
    n = sp.Poly(f_poly, x).degree()
    fp = sp.diff(f_poly, x)
    g = sp.expand(n * f_poly - x * fp)
    num = sp.expand(fp * g.subs(x, y) - g * fp.subs(x, y))
    quot = sp.Poly(sp.cancel(num / (x - y)), x, y)
    B = sp.zeros(n - 1, n - 1)
    for i in range(n - 1):
        for j in range(n - 1):
            B[i, j] = -sp.Rational(1, n) * quot.coeff_monomial(x**(n - 2 - i) * y**(n - 2 - j))
    return B


def inertia_from_eigvals_approx(M_num):
    """Exact signature (pi, nu, rho) of a small real symmetric matrix via LDL^T / Sylvester pivots
    or characteristic polynomial Sturm sign changes (exact over Q via SymPy!)."""
    lam = sp.Symbol('_lam')
    charp = sp.Poly(M_num.charpoly(lam).as_expr(), lam)
    # Descartes' rule on real-rooted charpoly of symmetric matrix!
    coeffs = charp.all_coeffs()
    # Strip trailing zeros (zero eigenvalues)
    zero_mult = 0
    while coeffs and coeffs[-1] == 0:
        coeffs.pop()
        zero_mult += 1
    # Positive eigenvalues = sign variations in coeffs; negative = remaining nonzero
    nz = [c for c in coeffs if c != 0]
    pos = sum(1 for a, b in zip(nz, nz[1:]) if a * b < 0)
    neg = len(coeffs) - 1 - pos
    return pos, neg, zero_mult


def main():
    x = sp.Symbol('x')
    print("=== 1. Degree n = 3 (Weber § 84): exact cubic certificate ===")
    p, q = sp.symbols('p q')
    B3w = weber_bezoutiant(x**3 + p * x + q, x)
    print("Cubic x^3 + p x + q, Weber-normalized B3 =", B3w.tolist())
    # Weber's Hessian coefficients for x^3 + p x + q: A0 = 3p, A1 = 9q, A2 = -p^2, D = -4p^3 - 27q^2, q0 = 27q
    A0, A1, A2 = 3 * p, 9 * q, -p**2
    D3 = -4 * p**3 - 27 * q**2
    q0 = 27 * q
    assert sp.expand(4 * A0 * A2 - A1**2 - 3 * D3) == 0
    assert sp.expand(4 * A0**3 + q0**2 + 27 * D3) == 0
    B3_weber = sp.Rational(-2, 3) * sp.Matrix([[A0, A1 / 2], [A1 / 2, A2]])
    assert B3w == B3_weber
    assert sp.simplify(6 * B3_weber.det() - B3_weber[0, 0]**3 + 2 * q0**2 / 27) == 0
    print("Verified Weber cubic syzygy: 6 det(B) = B_11^3 - 54 q^2 <= B_11^3 (forbids nu = 2).")

    print("\n=== 2. Degree n = 4 (Weber § 84): quartic identity forbids nu = 3 ===")
    a, b, c = sp.symbols('a b c')
    B4 = sp.Matrix([
        [-2 * a, -3 * b, -4 * c],
        [-3 * b, a**2 - 4 * c, sp.Rational(1, 2) * a * b],
        [-4 * c, sp.Rational(1, 2) * a * b, -sp.Rational(1, 4) * (8 * a * c - 3 * b**2)]
    ])
    M1 = B4[0, 0]
    M2 = sp.expand(B4[:2, :2].det())
    M3 = sp.expand(B4.det())
    D4 = sp.expand((4 * (a**2 + 12 * c)**3 - (2 * a**3 - 72 * a * c + 27 * b**2)**2) / 27)
    assert sp.simplify(M3 - D4 / 4) == 0
    # Weber's p. 184 identity expressed purely in entries/minors (M1=B22, B11, M2, M3=det B4):
    B11 = B4[1, 1]
    id4 = sp.expand(108 * M3 - (4 * (M1**2 - 3 * B11)**3 - (2 * M1 * (M1**2 - 3 * B11) - 3 * M2)**2))
    assert id4 == 0
    print("Verified det(B4) = (1/4) D_4 and exact identity:")
    print("  108 det(B4) = 4(M1^2 - 3 B11)^3 - (2 M1(M1^2 - 3 B11) - 3 M2)^2.")
    print("  When M1 < 0 and M2 > 0, B11 = (M2 + B12^2)/M1 < 0, forcing 108 det(B4) >= 9 B11^2 (3 M1^2 - 12 B11) > 0 => nu != 3!")

    print("\n=== 3. Degree n = 5: 4x4 self-Bezoutiant B5(f) signature census ===")
    # Standard Hermite-Bezoutiant (1/n factor normalized so B = H^T D H with positive definite = all real):
    # Actually check sign of weber_bezoutiant on (x-2)(x-1)x(x+1)(x+2) = x^5 - 5x^3 + 4x:
    f5_real = sp.expand((x - 2) * (x - 1) * x * (x + 1) * (x + 2))
    B5_real = weber_bezoutiant(f5_real, x)
    # Ensure sign convention has all-real => positive definite (4, 0, 0)
    sig_real = inertia_from_eigvals_approx(B5_real)
    sign_fix = -1 if sig_real == (0, 4, 0) else 1
    assert inertia_from_eigvals_approx(sign_fix * B5_real) == (4, 0, 0)

    c3, c2, c1, c0 = sp.symbols('c3 c2 c1 c0')
    f5_gen = x**5 + c3 * x**3 + c2 * x**2 + c1 * x + c0
    B5_gen = sign_fix * weber_bezoutiant(f5_gen, x)
    # Verify Weber's quintic example x^5 + x^2 + a (p. 184):
    B5_web = B5_gen.subs({c3: 0, c2: 1, c1: 0, c0: a})
    print("Weber quintic x^5 + x^2 + a: det(B5) =", sp.factor(B5_web.det()))

    rng = random.Random(20261226)
    counts = {}
    for _ in range(300):
        vals = {c3: sp.Rational(rng.randint(-8, 8)),
                c2: sp.Rational(rng.randint(-8, 8)),
                c1: sp.Rational(rng.randint(-8, 8)),
                c0: sp.Rational(rng.randint(-8, 8))}
        M = B5_gen.subs(vals)
        sig = inertia_from_eigvals_approx(M)
        counts[sig] = counts.get(sig, 0) + 1
    print(f"Exact inertia (pi, nu, rho) over 300 depressed quintics: {sorted(counts.items())}")
    assert all(sig[1] <= 2 for sig in counts)
    print("Confirmed: nu <= floor(5/2) = 2 on all 300 quintics (nu = 3, 4 strictly absent).")


if __name__ == '__main__':
    main()
