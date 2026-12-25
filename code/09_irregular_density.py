#!/usr/bin/env python3
"""Irregular negative determinants (Gauss, Disquisitiones Arithmeticae, Art. 306 VIII).

Self-contained pure-Python verification and tabulation up to D = 20,000:
  1. Verifies all 13 irregular negative determinants -D (D <= 1000) listed by Gauss
     and exposes the 5 he omitted: 468, 544 (exponent 2) and 547, 931, 972 (exponent 3).
  2. Cross-checks the fast p-Sylow algorithm against direct brute-force principal-genus
     enumeration for all 1 <= D <= 1000.
  3. Checks Gauss's 2nd and 10th thousands, lists all 8 determinants below 10,000 with
     irregularity exponent > 3, and tests Gauss's three infinite families up to D = 20,000.
  4. Tabulates irregularity frequencies up to D = 20,000 (all negative determinants -D
     and fundamental negative discriminants -Delta) alongside the Fouvry-Kluners (2007)
     and Cohen-Lenstra (1984) limiting constants.

CC0 1.0.
"""
from collections import Counter
import math
import time


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    for d in range(2, math.isqrt(n) + 1):
        if n % d == 0:
            return False
    return True


def prime_powers(n: int) -> list[tuple[int, int]]:
    factors = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            k = 0
            while n % d == 0:
                n //= d
                k += 1
            factors.append((d, k))
        d += 1 if d == 2 else 2
    if n > 1:
        factors.append((n, 1))
    return factors


def reduce_form(a: int, b: int, c: int) -> tuple[int, int, int]:
    """Gauss-reduce a positive-definite binary quadratic form ax^2 + bxy + cy^2."""
    while True:
        if a > c or (a == c and b < 0):
            a, b, c = c, -b, a
        if not (-a < b <= a):
            k = (a - b) // (2 * a)
            b, c = b + 2 * k * a, a * k * k + b * k + c
            continue
        break
    return (a, b, c)


def egcd(x: int, y: int) -> tuple[int, int, int]:
    old_r, r = x, y
    old_s, s = 1, 0
    old_t, t = 0, 1
    while r:
        q = old_r // r
        old_r, r = r, old_r - q * r
        old_s, s = s, old_s - q * s
        old_t, t = t, old_t - q * t
    return old_r, old_s, old_t


def compose(
    f1: tuple[int, int, int], f2: tuple[int, int, int], disc: int
) -> tuple[int, int, int]:
    """Dirichlet-Gauss composition of two primitive forms of discriminant disc < 0."""
    a1, b1, _ = f1
    a2, b2, _ = f2
    s = (b1 + b2) >> 1
    d1, x1, y1 = egcd(a1, a2)
    d, u, v = egcd(d1, s)
    a3 = (a1 * a2) // (d * d)
    b3 = (
        (a1 * u * x1 * b2 + a2 * u * y1 * b1 + v * ((b1 * b2 + disc) >> 1)) // d
    ) % (2 * a3)
    c3 = (b3 * b3 - disc) // (4 * a3)
    return reduce_form(a3, b3, c3)


def form_pow(
    f: tuple[int, int, int], exp: int, id_form: tuple[int, int, int], disc: int
) -> tuple[int, int, int]:
    res, base = id_form, f
    while exp > 0:
        if exp & 1:
            res = compose(res, base, disc)
        exp >>= 1
        if exp:
            base = compose(base, base, disc)
    return res


def enumerate_gauss_forms(limit: int) -> list[list[tuple[int, int, int]]]:
    """Return properly primitive reduced forms (a, 2b, c) with ac - b^2 = D <= limit."""
    forms_by_d: list[list[tuple[int, int, int]]] = [[] for _ in range(limit + 1)]
    gcd = math.gcd
    for a in range(1, math.isqrt(4 * limit // 3) + 1):
        b_lo = -((a - 1) // 2)
        b_hi = a // 2
        for b in range(b_lo, b_hi + 1):
            b2 = b * b
            c_lo = a + 1 if b < 0 else a
            c_hi = (limit + b2) // a
            if c_lo > c_hi:
                continue
            g_ab = gcd(a, 2 * abs(b))
            if g_ab == 1:
                for c in range(c_lo, c_hi + 1):
                    forms_by_d[a * c - b2].append((a, 2 * b, c))
            else:
                for c in range(c_lo, c_hi + 1):
                    if gcd(g_ab, c) == 1:
                        forms_by_d[a * c - b2].append((a, 2 * b, c))
    return forms_by_d


def irregularity_exponent(
    forms: list[tuple[int, int, int]], disc: int, id_form: tuple[int, int, int]
) -> int:
    """Exact irregularity exponent |G_0| / exp(G_0) where G_0 = Cl(disc)^2."""
    h = len(forms)
    genera = sum(1 for a, b, c in forms if b == 0 or b == a or a == c)
    assert h % genera == 0
    n = h // genera
    sq_primes = [(p, k) for p, k in prime_powers(n) if k >= 2]
    if not sq_primes:
        return 1
    irreg = 1
    for p, k in sq_primes:
        # x -> x^(2 * n / p^k) surjects Cl(disc) onto the p-Sylow subgroup of G_0 = Cl^2.
        e2m = 2 * (n // (p ** k))
        max_j = 0
        for f in forms:
            if f == id_form:
                continue
            y = form_pow(f, e2m, id_form, disc)
            if y == id_form:
                continue
            cur, j = y, 0
            while cur != id_form:
                cur = form_pow(cur, p, id_form, disc)
                j += 1
            if j > max_j:
                max_j = j
                if max_j == k:
                    break
        if max_j < k:
            irreg *= p ** (k - max_j)
    return irreg


def irregularity_exponent_bruteforce(
    forms: list[tuple[int, int, int]], disc: int, id_form: tuple[int, int, int]
) -> int:
    """Direct brute-force computation of |G_0| / exp(G_0) for independent cross-checking."""
    pg = {compose(f, f, disc) for f in forms}
    max_ord = 1
    for f in pg:
        cur, order = f, 1
        while cur != id_form:
            cur = compose(cur, f, disc)
            order += 1
        if order > max_ord:
            max_ord = order
    assert len(pg) % max_ord == 0
    return len(pg) // max_ord


def cohen_lenstra_gerth_constants(prime_bound: int = 2000) -> tuple[float, float, float, float]:
    """Return (P(r4 >= 2), P(3-part non-cyclic), P(odd part non-cyclic), P(fund disc irreg))."""
    def eta_inf(p: int) -> float:
        return math.prod(1.0 - p ** (-k) for k in range(1, 80))

    p_r4_le1 = 3.0 * eta_inf(2)
    p3_cyc = eta_inf(3) * (1.0 + 3.0 / 4.0)
    p_odd_cyc = 1.0
    for p in range(3, prime_bound):
        if is_prime(p):
            p_odd_cyc *= eta_inf(p) * (1.0 + p / ((p - 1) ** 2))
    return (
        1.0 - p_r4_le1,
        1.0 - p3_cyc,
        1.0 - p_odd_cyc,
        1.0 - p_r4_le1 * p_odd_cyc,
    )


def main() -> None:
    limit = 20000
    t0 = time.time()
    forms_by_d = enumerate_gauss_forms(limit)
    exps = [1] * (limit + 1)
    for d in range(1, limit + 1):
        exps[d] = irregularity_exponent(forms_by_d[d], -4 * d, (1, 0, d))
    elapsed = time.time() - t0
    print(f"Computed exact irregularity exponents for all 1 <= D <= {limit} in {elapsed:.2f}s.\n")

    # 1. Cross-check fast algorithm against brute force on 1 <= D <= 1000
    for d in range(1, 1001):
        bf = irregularity_exponent_bruteforce(forms_by_d[d], -4 * d, (1, 0, d))
        assert bf == exps[d], f"Mismatch at D={d}: fast={exps[d]}, bf={bf}"

    # 2. Compare against Gauss's Art. 306 VIII list for D <= 1000
    gauss_e2 = [576, 580, 820, 884, 900]
    gauss_e3 = [243, 307, 339, 459, 675, 755, 891, 974]
    actual_e2 = [d for d in range(1, 1001) if exps[d] == 2]
    actual_e3 = [d for d in range(1, 1001) if exps[d] == 3]
    actual_gt3 = [d for d in range(1, 1001) if exps[d] > 3]
    missed_e2 = sorted(set(actual_e2) - set(gauss_e2))
    missed_e3 = sorted(set(actual_e3) - set(gauss_e3))

    assert set(gauss_e2).issubset(actual_e2)
    assert set(gauss_e3).issubset(actual_e3)
    assert missed_e2 == [468, 544]
    assert missed_e3 == [547, 931, 972]
    assert actual_gt3 == []

    print("=== First thousand (1 <= D <= 1000) ===")
    print(f"  Gauss's 13 (all verified):  exp 2 = {gauss_e2}")
    print(f"                              exp 3 = {gauss_e3}")
    print(f"  Omitted by Gauss (5):       exp 2 = {missed_e2}")
    print(f"                              exp 3 = {missed_e3}")
    print(f"  Exact total for D <= 1000:  {len(actual_e2) + len(actual_e3)} (7 exp 2, 11 exp 3)\n")

    # 3. Check Gauss's 2nd and 10th thousands, exp > 3 below 10,000, and his three families
    print("=== Gauss's Art. 306 VIII counts across thousands ===")
    gauss_thousands = [
        ("1st  (1..1000)", 1, 1000, (5, 8)),
        ("2nd  (1001..2000)", 1001, 2000, (13, 15)),
        ("10th (9001..10000)", 9001, 10000, (31, 32)),
        ("20th (19001..20000)", 19001, 20000, None),
    ]
    for label, lo, hi, g_pair in gauss_thousands:
        c = Counter(exps[d] for d in range(lo, hi + 1) if exps[d] > 1)
        tot = sum(c.values())
        g_str = f"Gauss: {g_pair[0]} (e=2), {g_pair[1]} (e=3)" if g_pair else "beyond Gauss's table"
        print(f"  {label:20s}: total={tot:3d} ({tot/10:5.2f}%)  exact={dict(sorted(c.items()))}  [{g_str}]")

    gt3_10k = [(d, exps[d]) for d in range(1, 10001) if exps[d] > 3]
    assert gt3_10k == [
        (3299, 9), (4352, 4), (4486, 5), (5537, 4),
        (6075, 9), (6272, 4), (6497, 4), (7966, 4),
    ]
    print(f"\n=== Determinants below 10,000 with irregularity exponent > 3 ({len(gt3_10k)} found) ===")
    print(" ", ", ".join(f"-{d} (e={e})" for d, e in gt3_10k))

    for name, seq in [
        ("-(216k+27), k>=1", range(243, limit + 1, 216)),
        ("-(1000k+75), k>=1", range(1075, limit + 1, 1000)),
        ("-(1000k+675), k>=0", range(675, limit + 1, 1000)),
    ]:
        bad = [d for d in seq if exps[d] % 3 != 0]
        assert not bad, f"Family {name} failed at {bad}"
    print("  Verified all three of Gauss's infinite families (3 | e) up to D = 20,000.\n")

    # 4. Cumulative frequency table up to D = 20,000 (all negative determinants -D)
    sqf = [True] * (limit + 1)
    sqf[0] = False
    for p in range(2, math.isqrt(limit) + 1):
        p2 = p * p
        for k in range(p2, limit + 1, p2):
            sqf[k] = False

    print("=== Cumulative irregularity for ALL negative determinants -D (1 <= D <= X) ===")
    print(f"{'X':>7s} {'irreg':>6s} {'share':>7s} {'even-e':>7s} {'odd-e':>6s} {'both':>5s} {'e>3':>5s} {'sqf share':>10s}")
    for x in (1000, 2000, 5000, 10000, 15000, 20000):
        ir = [exps[d] for d in range(1, x + 1) if exps[d] > 1]
        ev = sum(1 for e in ir if e % 2 == 0)
        od = sum(1 for e in ir if (e & (e - 1)) != 0)
        both = sum(1 for e in ir if e % 2 == 0 and (e & (e - 1)) != 0)
        gt3 = sum(1 for e in ir if e > 3)
        sqf_n = sum(1 for d in range(1, x + 1) if sqf[d])
        sqf_ir = sum(1 for d in range(1, x + 1) if sqf[d] and exps[d] > 1)
        print(
            f"{x:7d} {len(ir):6d} {100*len(ir)/x:6.2f}% {ev:7d} {od:6d} {both:5d} {gt3:5d} {100*sqf_ir/sqf_n:9.2f}%"
        )

    # 5. Fundamental negative discriminants -Delta <= 20,000 vs asymptotic limits
    fund_forms: dict[int, list[tuple[int, int, int]]] = {}
    for dabs in range(3, limit + 1):
        disc = -dabs
        if disc % 4 == 1 and sqf[dabs]:
            fund_forms[dabs] = []
        elif disc % 4 == 0:
            m = dabs // 4
            if m % 4 in (1, 2) and sqf[m]:
                fund_forms[dabs] = []

    gcd = math.gcd
    for a in range(1, math.isqrt(limit // 3) + 1):
        for b in range(-a + 1, a + 1):
            b2 = b * b
            c_lo = a + 1 if b < 0 else a
            c_hi = (limit + b2) // (4 * a)
            g_ab = gcd(a, abs(b))
            for c in range(c_lo, c_hi + 1):
                dabs = 4 * a * c - b2
                if dabs in fund_forms and (g_ab == 1 or gcd(g_ab, c) == 1):
                    fund_forms[dabs].append((a, b, c))

    fund_exps: dict[int, int] = {}
    for dabs, forms in sorted(fund_forms.items()):
        id_f = (1, 0, dabs // 4) if dabs % 4 == 0 else (1, 1, (1 + dabs) // 4)
        fund_exps[dabs] = irregularity_exponent(forms, -dabs, id_f)

    p_even, p_3, p_odd, p_comb = cohen_lenstra_gerth_constants()
    print("\n=== Fundamental negative discriminants -Delta <= X (maximal orders O_K) ===")
    print(f"{'X':>7s} {'fund N':>7s} {'irreg':>6s} {'share':>7s} {'even-e':>7s} {'odd-e':>6s}")
    for x in (1000, 5000, 10000, 20000):
        sub = [e for d, e in fund_exps.items() if d <= x]
        nt = len(sub)
        ir = sum(1 for e in sub if e > 1)
        ev = sum(1 for e in sub if e % 2 == 0)
        od = sum(1 for e in sub if (e & (e - 1)) != 0)
        print(f"{x:7d} {nt:7d} {ir:6d} {100*ir/nt:6.2f}% {ev:7d} {od:6d}")

    print("\n=== Asymptotic limits for fundamental negative discriminants ===")
    print(f"  2-part (r_4 >= 2, PROVED Fouvry-Kluners 2007): {100*p_even:6.4f}%  (1 - 3*eta_inf(2))")
    print(f"  3-part non-cyclic (OPEN, Cohen-Lenstra 1984):  {100*p_3:6.4f}%")
    print(f"  Odd part non-cyclic (OPEN, Cohen-Lenstra):     {100*p_odd:6.4f}%")
    print(f"  Combined irregular (OPEN, Cohen-Lenstra-Gerth):{100*p_comb:6.4f}%  (ratio irreg/reg = {p_comb/(1-p_comb):.4f})")


if __name__ == "__main__":
    main()
