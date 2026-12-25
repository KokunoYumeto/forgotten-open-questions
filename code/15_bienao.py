"""15_bienao.py: Dihedral angles and Dehn-invariant tests for 3-orthoschemes (Liu Hui's bienao).

A 3-orthoscheme (bienao) ABCD has vertices A=(0,0,0), B=(a,0,0), C=(a,b,0), D=(a,b,c)
with a, b, c > 0, so the path AB, BC, CD consists of three mutually orthogonal edges of
lengths a, b, c and diagonal AD of length d = sqrt(a^2 + b^2 + c^2).

Checks performed (pure Python standard library):
  1. Explicit outward face-normal computation verifying all 6 dihedral angles:
     BC, AC, BD have angle pi/2; AB has alpha = arctan(c/b); CD has gamma = arctan(a/b);
     AD has delta = arccos(sin(alpha)*sin(gamma)) = arctan(b*d/(a*c)).
  2. Exhaustive rational-angle scan of cos(delta) = sin(alpha)*sin(gamma) for all
     0 < alpha, gamma, delta < pi/2 with denominator <= 180 (or 360 with --full),
     with 45-digit Decimal certification of every candidate to reject float coincidences.
  3. Exact algebraic check of the symmetric case a = c: verifies the two 2-power
     exceptions (u, v) in {(3, 2), (5, 6)} in Q(sqrt(-7)) and the odd-prime obstruction
     on coprime pairs (u, v) with 1 <= v <= 30, u <= 45, 2u^2 > v^2.
  4. Exact search over all primitive integer triples (a, c, d) with 1 <= a <= c < d <= D_MAX
     and m = d^2 - a^2 - c^2 > 0 (D_MAX = 250 by default, 500 with --full). Because
     zeta = e^{2i(a*alpha + c*gamma + d*delta)} lies in Q(sqrt(-m)), D = 0 iff zeta^4 = 1
     or zeta^6 = 1, forcing 12*(a*alpha + c*gamma + d*delta)/pi to be an integer; every
     candidate within 1e-6 of an integer is certified in exact Fraction arithmetic.

Run:
  python -X utf8 -B 15_bienao.py          (~5 seconds)
  python -X utf8 -B 15_bienao.py --full   (denom <= 360 and d <= 500)
CC0 1.0.
"""
import decimal
import math
import sys
import time
from decimal import Decimal
from fractions import Fraction
from math import acos, atan, cos, gcd, pi, sin, sqrt


def dot(u, v):
    return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]


def cross(u, v):
    return (
        u[1] * v[2] - u[2] * v[1],
        u[2] * v[0] - u[0] * v[2],
        u[0] * v[1] - u[1] * v[0],
    )


def sub(u, v):
    return (u[0] - v[0], u[1] - v[1], u[2] - v[2])


def unit(u):
    n = sqrt(dot(u, u))
    return (u[0] / n, u[1] / n, u[2] / n)


def verify_dihedrals(triples):
    """Verify all six dihedral angles directly from vertex coordinates and outward normals."""
    max_err = 0.0
    for a, b, c in triples:
        V = {
            'A': (0.0, 0.0, 0.0),
            'B': (float(a), 0.0, 0.0),
            'C': (float(a), float(b), 0.0),
            'D': (float(a), float(b), float(c)),
        }
        faces = {'D': ('A', 'B', 'C'), 'A': ('B', 'C', 'D'), 'C': ('A', 'B', 'D'), 'B': ('A', 'C', 'D')}
        normals = {}
        for opp, (p, q, r) in faces.items():
            n = cross(sub(V[q], V[p]), sub(V[r], V[p]))
            if dot(n, sub(V[opp], V[p])) > 0:
                n = (-n[0], -n[1], -n[2])
            normals[opp] = unit(n)
        edge_faces = {
            'AB': ('C', 'D'), 'BC': ('A', 'D'), 'CD': ('A', 'B'),
            'AC': ('B', 'D'), 'BD': ('A', 'C'), 'AD': ('B', 'C'),
        }
        alpha = atan(c / b)
        gamma = atan(a / b)
        d = sqrt(a * a + b * b + c * c)
        delta_cos = acos(sin(alpha) * sin(gamma))
        delta_tan = atan(b * d / (a * c))
        expected = {
            'AB': (a, alpha), 'CD': (c, gamma), 'AD': (d, delta_cos),
            'BC': (b, pi / 2), 'AC': (sqrt(a * a + b * b), pi / 2), 'BD': (sqrt(b * b + c * c), pi / 2),
        }
        max_err = max(max_err, abs(delta_cos - delta_tan))
        for e, (o1, o2) in edge_faces.items():
            c_th = max(-1.0, min(1.0, -dot(normals[o1], normals[o2])))
            th = acos(c_th)
            L = sqrt(dot(sub(V[e[1]], V[e[0]]), sub(V[e[1]], V[e[0]])))
            exp_L, exp_th = expected[e]
            max_err = max(max_err, abs(L - exp_L), abs(th - exp_th))
    return max_err


def _dec_sin_cos(x):
    """Compute (sin(x), cos(x)) for Decimal x in [0, pi/2] via Taylor series."""
    x2 = x * x
    s = t = x
    k = 1
    while abs(t) > Decimal('1e-46'):
        k += 2
        t = -t * x2 / (k * (k - 1))
        s += t
    c = t = Decimal(1)
    k = 0
    while abs(t) > Decimal('1e-46'):
        k += 2
        t = -t * x2 / (k * (k - 1))
        c += t
    return s, c


def _certify_rational_triple(ka, kg, kd):
    """Verify sin(ka*pi)*sin(kg*pi) == cos(kd*pi) to 40+ digits using Decimal."""
    with decimal.localcontext() as ctx:
        ctx.prec = 52
        PI = Decimal('3.1415926535897932384626433832795028841971693993751058')
        sa, _ = _dec_sin_cos(PI * ka[0] / ka[1])
        sg, _ = _dec_sin_cos(PI * kg[0] / kg[1])
        _, cd = _dec_sin_cos(PI * kd[0] / kd[1])
        return abs(sa * sg - cd) < Decimal('1e-40')


def rational_angle_scan(max_denom=180):
    """Find all rational angles alpha, gamma, delta in (0, pi/2) with denom <= max_denom
    satisfying cos(delta) = sin(alpha)*sin(gamma), with 40-digit Decimal certification."""
    angles = []
    for q in range(3, max_denom + 1):
        for p in range(1, (q + 1) // 2):
            if gcd(p, q) == 1:
                v = p * pi / q
                angles.append(((p, q), sin(v), cos(v)))
    SCALE = 10**9
    buckets = {}
    for k, _, cv in angles:
        b = int(round(cv * SCALE))
        for off in (-1, 0, 1):
            buckets.setdefault(b + off, []).append((k, cv))
    candidates = set()
    n = len(angles)
    for i in range(n):
        ka, sa, _ = angles[i]
        for j in range(i, n):
            kg, sg, _ = angles[j]
            prod = sa * sg
            cand = buckets.get(int(round(prod * SCALE)))
            if cand is not None:
                for kd, cv in cand:
                    if abs(prod - cv) < 1e-11:
                        candidates.add((ka, kg, kd))
    hits = sorted(t for t in candidates if _certify_rational_triple(*t))
    return n, len(candidates), hits


def qmul(z1, z2, m):
    """Multiply (x1 + y1*sqrt(-m)) * (x2 + y2*sqrt(-m)) exactly."""
    return (z1[0] * z2[0] - m * z1[1] * z2[1], z1[0] * z2[1] + z1[1] * z2[0])


def qpow(z, n, m):
    res = (Fraction(1), Fraction(0))
    base = z
    while n > 0:
        if n & 1:
            res = qmul(res, base, m)
        base = qmul(base, base, m)
        n >>= 1
    return res


def is_quad_root_of_unity(z, m):
    """In Q(sqrt(-m)) (m > 0), the only roots of unity satisfy z^4 = 1 or z^6 = 1."""
    z2 = qmul(z, z, m)
    z4 = qmul(z2, z2, m)
    if z4 == (1, 0):
        return True
    z6 = qmul(z4, z2, m)
    return z6 == (1, 0)


def check_symmetric_case():
    """Verify the two 2-power exceptions (3,2) and (5,6) and check coprime symmetric pairs."""
    exc = []
    for u, v in [(3, 2), (5, 6)]:
        m = 4 * u * u - 2 * v * v
        N = 4 * u * u - v * v
        neg_e2a = (Fraction(v * v - m, N), Fraction(-2 * v, N))
        ed = (Fraction(v * v, N), Fraction(2 * u, N))
        zeta = qmul(qpow(neg_e2a, v, m), qpow(ed, 2 * u, m), m)
        assert zeta[0] ** 2 + m * zeta[1] ** 2 == 1
        exc.append((u, v, m, zeta[0].denominator, is_quad_root_of_unity(zeta, m)))

    checked = 0
    integral_hits = 0
    for v in range(1, 31):
        u_min = int(v / sqrt(2)) + 1
        for u in range(u_min, 46):
            if gcd(u, v) != 1 or 2 * u * u <= v * v:
                continue
            checked += 1
            m = 4 * u * u - 2 * v * v
            N = 4 * u * u - v * v
            neg_e2a = (Fraction(v * v - m, N), Fraction(-2 * v, N))
            ed = (Fraction(v * v, N), Fraction(2 * u, N))
            zeta = qmul(qpow(neg_e2a, v, m), qpow(ed, 2 * u, m), m)
            if is_quad_root_of_unity(zeta, m):
                integral_hits += 1
    return exc, checked, integral_hits


def exact_integer_acd_search(d_max=250):
    """Exact search over all primitive integer triples (a, c, d) with 1 <= a <= c < d <= d_max
    and m = d^2 - a^2 - c^2 > 0."""
    tested = 0
    near_candidates = 0
    exact_hits = []
    c_over_pi = 12.0 / pi
    _atan = atan
    _sqrt = sqrt
    _gcd = gcd
    _isqrt = math.isqrt
    for d in range(2, d_max + 1):
        d2 = d * d
        for a in range(1, d):
            a2 = a * a
            rem = d2 - a2
            c_lim = _isqrt(rem - 1)
            if c_lim >= d:
                c_lim = d - 1
            if c_lim < a:
                continue
            g_ad = _gcd(a, d)
            for c in range(a, c_lim + 1):
                if g_ad != 1 and _gcd(g_ad, c) != 1:
                    continue
                m = rem - c * c
                tested += 1
                b = _sqrt(m)
                val = (a * _atan(c / b) + c * _atan(a / b) + d * _atan(b * d / (a * c))) * c_over_pi
                if abs(val - round(val)) < 1e-6:
                    near_candidates += 1
                    ma, mc = m + a2, m + c * c
                    e2a = (Fraction(m - c * c, mc), Fraction(2 * c, mc))
                    e2g = (Fraction(m - a2, ma), Fraction(2 * a, ma))
                    den = ma * mc
                    e2d = (Fraction(a2 * c * c - d2 * m, den), Fraction(2 * a * c * d, den))
                    z = qmul(qmul(qpow(e2a, a, m), qpow(e2g, c, m), m), qpow(e2d, d, m), m)
                    if is_quad_root_of_unity(z, m):
                        exact_hits.append((a, c, d, m))
    return tested, near_candidates, exact_hits


if __name__ == '__main__':
    full = '--full' in sys.argv[1:]
    max_denom = 360 if full else 180
    d_max = 500 if full else 250

    t0 = time.perf_counter()
    sample_triples = [(1, 1, 1), (5, 4, 7), (1, 2, 3), (2, 3, 5), (1, sqrt(2), 1), (3, sqrt(7), 3)]
    err = verify_dihedrals(sample_triples)
    print(f"1. Outward-normal dihedral check ({len(sample_triples)} triples): max error = {err:.2e}")

    t1 = time.perf_counter()
    n_ang, n_cand, r_hits = rational_angle_scan(max_denom)
    print(f"2. Rational-angle scan (denom <= {max_denom}, {n_ang:,} angles): "
          f"{n_cand} float candidates -> certified hits = {r_hits} [{time.perf_counter()-t1:.2f}s]")

    t2 = time.perf_counter()
    exc, checked, sym_hits = check_symmetric_case()
    print(f"3. Symmetric case (a = c): {checked} coprime pairs exact-checked -> {sym_hits} hits [{time.perf_counter()-t2:.2f}s]")
    for u, v, m, den, ok in exc:
        print(f"   2-power exception (u,v)=({u},{v}), m={m}: root_of_unity={ok}, zeta denom={den}")

    t3 = time.perf_counter()
    tested, near, hits = exact_integer_acd_search(d_max)
    print(f"4. Exact integer (a, c, d) search (1 <= a <= c < d <= {d_max}): "
          f"{tested:,} primitive triples, {near} near-hits certified, {len(hits)} exact D=0 hits [{time.perf_counter()-t3:.2f}s]")
    print(f"Total time: {time.perf_counter()-t0:.2f}s")
