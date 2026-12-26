"""03_abel_cf.py: exact Abel continued fraction (Memoir XI, eq. 24) for monic
squarefree sextics R(x) in Q[x], verifying periodic jump patterns and Pell equations.
Single-threaded pure Python (stdlib only)."""
import sys
from fractions import Fraction

sys.stdout.reconfigure(encoding='utf-8', errors='replace')


def p_trim(p):
    p = list(p)
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p


def p_deg(p):
    p = p_trim(p)
    return -1 if p == [0] else len(p) - 1


def p_add(a, b):
    res = [Fraction(0)] * max(len(a), len(b))
    for i, x in enumerate(a):
        res[i] += x
    for i, x in enumerate(b):
        res[i] += x
    return p_trim(res)


def p_sub(a, b):
    return p_add(a, [-x for x in b])


def p_mul(a, b):
    res = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            res[i + j] += x * y
    return p_trim(res)


def p_divmod(a, b):
    a, b = p_trim(a), p_trim(b)
    da, db = p_deg(a), p_deg(b)
    if da < db:
        return [Fraction(0)], a
    q = [Fraction(0)] * (da - db + 1)
    rem = list(a)
    for i in range(da - db, -1, -1):
        c = rem[i + db] / b[db]
        q[i] = c
        for j in range(db + 1):
            rem[i + j] -= c * b[j]
    return p_trim(q), p_trim(rem)


def p_deriv(p):
    return [Fraction(0)] if len(p) <= 1 else p_trim([p[i] * i for i in range(1, len(p))])


def p_resultant(a, b):
    a, b = p_trim(a), p_trim(b)
    da, db = p_deg(a), p_deg(b)
    if da < 0 or db < 0:
        return Fraction(0)
    if db == 0:
        return b[0] ** da
    if da == 0:
        return a[0] ** db
    _, r = p_divmod(a, b)
    if r == [0]:
        return Fraction(0)
    dr = p_deg(r)
    sgn = -1 if (da * db) % 2 else 1
    return sgn * (b[-1] ** (da - dr)) * p_resultant(b, r)


def p_disc(p):
    p = p_trim(p)
    n = p_deg(p)
    sgn = -1 if (n * (n - 1) // 2) % 2 else 1
    return sgn * p_resultant(p, p_deriv(p)) / p[-1]


def abel_cf(R, max_steps=30):
    R = [Fraction(x) for x in R]
    n = p_deg(R) // 2
    assert R[-1] == 1 and p_deg(R) == 2 * n
    r = [Fraction(0)] * (n + 1)
    r[n] = Fraction(1)
    for k in range(n - 1, -1, -1):
        r[k] = (R[n + k] - p_mul(r, r)[n + k]) / 2
    s_prev, s_cur, r_cur = [Fraction(1)], p_sub(R, p_mul(r, r)), r
    p_prev, p_cur = [Fraction(1)], r
    q_prev, q_cur = [Fraction(0)], [Fraction(1)]
    degs = []
    for m in range(max_steps):
        if p_deg(s_cur) <= 0:
            pell = p_sub(p_mul(p_cur, p_cur), p_mul(p_mul(q_cur, q_cur), R))
            assert p_deg(pell) == 0 and pell[0] == ((-1) ** (m - 1)) * s_cur[0]
            assert degs == degs[::-1]
            return m, degs, pell[0], p_deg(p_cur)
        mu, eps = p_divmod(r_cur, s_cur)
        degs.append(p_deg(mu))
        r_nxt = p_sub(r_cur, p_mul([Fraction(2)], eps))
        s_nxt = p_add(s_prev, p_mul([Fraction(4)], p_mul(eps, mu)))
        two_mu = p_mul([Fraction(2)], mu)
        p_prev, p_cur = p_cur, p_add(p_prev, p_mul(two_mu, p_cur))
        q_prev, q_cur = q_cur, p_add(q_prev, p_mul(two_mu, q_cur))
        r_cur, s_prev, s_cur = r_nxt, s_cur, s_nxt
    return None, degs, None, None


if __name__ == '__main__':
    examples = [
        ("(x^3 + x + 1)^2 - 4x", p_sub(p_mul([1, 1, 0, 1], [1, 1, 0, 1]), [0, 4])),
        ("(x^3 - x^2 + x + 1)^2 - 4x", p_sub(p_mul([1, 1, -1, 1], [1, 1, -1, 1]), [0, 4])),
        ("(x-1)^2 (x^2+2x+1)^2 + 4x(x-1)", p_add(p_mul(p_mul([-1, 1], [-1, 1]), p_mul([1, 2, 1], [1, 2, 1])), [0, -4, 4])),
        ("(x^3 - x^2 + x/2 + 1)^2 - 2x", p_sub(p_mul([1, Fraction(1, 2), -1, 1], [1, Fraction(1, 2), -1, 1]), [0, 2])),
    ]
    for label, R in examples:
        disc = p_disc(R)
        assert disc != 0
        m, degs, pell, N = abel_cf(R, 25)
        j2 = degs.count(2)
        print(f"{label}")
        print(f"  m={m:2d}, jumps(deg=2)={j2}, N=deg(p_m)={N:2d}, p_m^2-q_m^2 R={pell}, disc={disc}")
        print(f"  pattern = {''.join(str(d) for d in degs)}")
