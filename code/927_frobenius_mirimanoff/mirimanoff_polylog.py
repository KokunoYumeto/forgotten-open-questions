#!/usr/bin/env python3
"""Verification of Frobenius (1910c, sec. 16) / Mirimanoff (1905) congruences
for Eulerian polynomials and finite polylogarithms, and F_p rank tests at n = 3, 4.

Pure standard library; no external packages required.
"""
from fractions import Fraction
import math


def bernoulli_mod_p(m: int, p: int) -> int:
    """Return the Bernoulli number B_m mod p (with B_1 = -1/2, valid when p-1 does not divide m or m=0)."""
    B = [Fraction(1)]
    for k in range(1, m + 1):
        s = sum(Fraction(math.comb(k + 1, j)) * B[j] for j in range(k))
        B.append(-s / (k + 1))
    val = B[m]
    return (val.numerator * pow(val.denominator, -1, p)) % p


def poly_trim(a: list[int]) -> list[int]:
    a = a[:]
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def poly_add(a: list[int], b: list[int], p: int) -> list[int]:
    n = max(len(a), len(b))
    res = [((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)) % p for i in range(n)]
    return poly_trim(res)


def poly_sub(a: list[int], b: list[int], p: int) -> list[int]:
    n = max(len(a), len(b))
    res = [((a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0)) % p for i in range(n)]
    return poly_trim(res)


def poly_mul(a: list[int], b: list[int], p: int) -> list[int]:
    res = [0] * (len(a) + len(b) - 1)
    for i, ca in enumerate(a):
        if ca:
            for j, cb in enumerate(b):
                res[i + j] = (res[i + j] + ca * cb) % p
    return poly_trim(res)


def poly_pow(a: list[int], e: int, p: int) -> list[int]:
    res, base = [1], a[:]
    while e > 0:
        if e & 1:
            res = poly_mul(res, base, p)
        base = poly_mul(base, base, p)
        e >>= 1
    return res


def poly_scale(a: list[int], s: int, p: int) -> list[int]:
    return poly_trim([(c * s) % p for c in a])


def poly_comp_1mx(a: list[int], p: int) -> list[int]:
    """Compute a(1 - x) in F_p[x]."""
    res = [0]
    pw = [1]
    one_mx = [1, p - 1]
    for c in a:
        if c:
            res = poly_add(res, poly_scale(pw, c, p), p)
        pw = poly_mul(pw, one_mx, p)
    return res


def eulerian_poly_mod_p(k: int, p: int) -> list[int]:
    """Frobenius's Eulerian polynomial R_k(x) mod p (R_1 = 1, R_2 = 1+x, R_3 = 1+4x+x^2, ...)."""
    poly = [1]
    for n in range(1, k):
        nxt = [0] * (n + 1)
        for i, c in enumerate(poly):
            nxt[i] = (nxt[i] + c) % p
            nxt[i + 1] = (nxt[i + 1] + n * c) % p
            if i > 0:
                nxt[i] = (nxt[i] + i * c) % p
                nxt[i + 1] = (nxt[i + 1] - i * c) % p
        poly = nxt
    return poly_trim(poly)


def finite_polylog(n: int, x: int, p: int) -> int:
    """Evaluate the finite n-th polylogarithm L_n(x) = sum_{k=1}^{p-1} x^k / k^n (mod p)."""
    return sum(pow(x, k, p) * pow(k, -n, p) for k in range(1, p)) % p


def rref_nullspace(rows: list[list[int]], p: int) -> tuple[int, list[list[int]]]:
    """Return (rank, nullspace basis) of a matrix over F_p."""
    m = len(rows)
    n = len(rows[0])
    A = [[v % p for v in row] for row in rows]
    pivots = []
    r = 0
    for c in range(n):
        piv = next((i for i in range(r, m) if A[i][c] != 0), None)
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = pow(A[r][c], -1, p)
        A[r] = [(v * inv) % p for v in A[r]]
        for i in range(m):
            if i != r and A[i][c] != 0:
                f = A[i][c]
                A[i] = [(A[i][j] - f * A[r][j]) % p for j in range(n)]
        pivots.append(c)
        r += 1
    piv_set = set(pivots)
    basis = []
    for fc in range(n):
        if fc not in piv_set:
            vec = [0] * n
            vec[fc] = 1
            for ri, pc in enumerate(pivots):
                vec[pc] = (-A[ri][fc]) % p
            basis.append(vec)
    return len(pivots), basis


def verify_frobenius_congruences() -> None:
    """Verify Frobenius (1910c, sec. 16) formulas (1)-(6) as exact congruences in F_p[x]
    and confirm the two 1910 misprints (coeff of x^{p-n} in (3) and 1/18 -> 1/3 in (6))."""
    primes = [7, 11, 13, 17, 19, 23, 29, 31]
    for p in primes:
        # (1): (1-x)^{p-1-k} R_k(x) == sum_{r=1}^{p-1} r^k x^{r-1} (mod p)
        for k in range(1, p):
            Rk = eulerian_poly_mod_p(k, p)
            lhs = poly_mul(poly_pow([1, p - 1], p - 1 - k, p), Rk, p)
            rhs = poly_trim([pow(r, k, p) for r in range(1, p)])
            assert lhs == rhs, f"Eq (1) failed at p={p}, k={k}"

        Rp2 = eulerian_poly_mod_p(p - 2, p)
        Rp3 = eulerian_poly_mod_p(p - 3, p)
        Rp4 = eulerian_poly_mod_p(p - 4, p)

        # (3): R_{p-1-n}(1-x) - (1/n!)(x-1)^{n-1} R_{p-2}(x)^n divisible by x^{p-n},
        # with x^{p-n} coefficient (1/n) * (-1)^{p-n} * B_{p-n} (fixing 1910 misprint -(1/n) h^n)
        for n in range(2, min(p - 1, 6)):
            Rp1n = eulerian_poly_mod_p(p - 1 - n, p)
            t1 = poly_comp_1mx(Rp1n, p)
            inv_nf = pow(math.factorial(n), -1, p)
            t2 = poly_scale(poly_mul(poly_pow([p - 1, 1], n - 1, p), poly_pow(Rp2, n, p), p), inv_nf, p)
            diff = poly_sub(t1, t2, p)
            assert all(diff[i] == 0 for i in range(p - n)), f"Eq (3) divisibility failed at p={p}, n={n}"
            coeff = diff[p - n] if p - n < len(diff) else 0
            expected = (pow(n, -1, p) * ((-1) ** (p - n)) * bernoulli_mod_p(p - n, p)) % p
            assert coeff == expected, f"Eq (3) leading coeff failed at p={p}, n={n}"

        # (4): R_{p-2}(1-x) == R_{p-2}(x) (mod p)
        assert poly_comp_1mx(Rp2, p) == Rp2, f"Eq (4) failed at p={p}"

        # (5): x^{p-1} R_{p-3}(x) + (1-x)^{p-1} R_{p-3}(1-x) == -1/2 R_{p-2}(x)^2 (mod p)
        lhs5 = poly_add(
            [0] * (p - 1) + Rp3,
            poly_mul(poly_pow([1, p - 1], p - 1, p), poly_comp_1mx(Rp3, p), p),
            p,
        )
        rhs5 = poly_scale(poly_pow(Rp2, 2, p), (-pow(2, -1, p)) % p, p)
        assert lhs5 == rhs5, f"Eq (5) failed at p={p}"

        # (6): with corrected 1/3 h^{p-3} (instead of 1910 printed 1/18 h^{p-3})
        t3_poly = [0]
        for j, c in enumerate(Rp4):
            piece = poly_scale([0] * (p - 5 - j) + poly_pow([p - 1, 1], j, p), c, p)
            t3_poly = poly_add(t3_poly, piece, p)
        lhs6 = poly_add(
            [0] * (p - 2) + Rp4,
            poly_mul(poly_pow([1, p - 1], p - 2, p), poly_comp_1mx(Rp4, p), p),
            p,
        )
        lhs6 = poly_sub(lhs6, poly_mul([0] * (p - 2) + poly_pow([1, p - 1], p - 2, p), t3_poly, p), p)
        Bp3 = bernoulli_mod_p(p - 3, p)
        rhs6 = poly_add(
            poly_scale(poly_pow(Rp2, 3, p), pow(6, -1, p), p),
            poly_scale([0] * (p - 3) + poly_pow([1, p - 1], p - 3, p), (pow(3, -1, p) * Bp3) % p, p),
            p,
        )
        assert lhs6 == rhs6, f"Eq (6) with 1/3 failed at p={p}"

        # Confirm the 1910 misprint 1/18 fails whenever B_{p-3} != 0 (mod p)
        if Bp3 != 0:
            rhs6_1910 = poly_add(
                poly_scale(poly_pow(Rp2, 3, p), pow(6, -1, p), p),
                poly_scale([0] * (p - 3) + poly_pow([1, p - 1], p - 3, p), (pow(18, -1, p) * Bp3) % p, p),
                p,
            )
            assert lhs6 != rhs6_1910

    print(f"[PASS] Frobenius (1)-(6) verified as exact F_p[x] congruences for p in {primes}.")
    print("       (Confirmed: 1910 printed 1/18 fails whenever p does not divide B_{p-3}; 1/3 holds identically.)")


def verify_polylog_and_four_term() -> None:
    """Verify the finite polylogarithm forms of (4)-(6), inversion, and Kontsevich's 4-term equation."""
    primes = [7, 11, 13, 17, 19, 23]
    for p in primes:
        Bp3 = bernoulli_mod_p(p - 3, p)
        inv2, inv3, inv6 = pow(2, -1, p), pow(3, -1, p), pow(6, -1, p)
        for x in range(2, p):
            l1 = finite_polylog(1, x, p)
            l1_1mx = finite_polylog(1, (1 - x) % p, p)
            assert l1_1mx == l1

            # Inversion: x * L_n(1/x) == (-1)^n * L_n(x) on F_p^*
            inv_x = pow(x, -1, p)
            for n in (1, 2, 3, 4):
                assert (x * finite_polylog(n, inv_x, p) - ((-1) ** n) * finite_polylog(n, x, p)) % p == 0

            # Mirimanoff (5) in finite polylog form
            l2 = finite_polylog(2, x, p)
            l2_1mx = finite_polylog(2, (1 - x) % p, p)
            assert (x * l2 + (1 - x) * l2_1mx + inv2 * l1 * l1) % p == 0

            # Mirimanoff (6) in finite polylog form
            l3 = finite_polylog(3, x, p)
            l3_1mx = finite_polylog(3, (1 - x) % p, p)
            s = ((x - 1) * inv_x) % p  # 1 - 1/x
            l3_s = finite_polylog(3, s, p)
            lhs = (x * l3 + (1 - x) * l3_1mx + x * x * (1 - x) * l3_s) % p
            rhs = (inv6 * pow(l1, 3, p) + inv3 * Bp3 * x * (1 - x)) % p
            assert lhs == rhs

            # Kontsevich 4-term equation for L_1(x)
            for y in range(2, p):
                if y == x:
                    continue
                t = (
                    l1
                    - finite_polylog(1, y, p)
                    + x * finite_polylog(1, (y * inv_x) % p, p)
                    + (1 - x) * finite_polylog(1, ((1 - y) * pow(1 - x, -1, p)) % p, p)
                ) % p
                assert t == 0

    print(f"[PASS] Finite polylogarithm forms of (4)-(6), inversion, and Kontsevich's 4-term identity verified for p in {primes}.")


def run_rank_tests() -> None:
    """Compare F_p linear-dependence rank of S_3-orbit finite polylogarithms at weights n = 3 and n = 4."""
    print("\n=== F_p Rank Tests: Single-Variable S_3-Orbit Congruences ===")
    print("Basis A (20 cols): x^a * {L_n(x), L_n(1-x), L_n(1-1/x), L_1(x)^n, 1} for 0 <= a <= 3")
    for p in [37, 41, 43, 47]:
        xs = list(range(2, p))
        for n, expected_null in [(3, 1), (4, 0)]:
            cols = []
            for fn in [
                lambda x, n=n, p=p: finite_polylog(n, x, p),
                lambda x, n=n, p=p: finite_polylog(n, (1 - x) % p, p),
                lambda x, n=n, p=p: finite_polylog(n, ((x - 1) * pow(x, -1, p)) % p, p),
                lambda x, n=n, p=p: pow(finite_polylog(1, x, p), n, p),
                lambda x: 1,
            ]:
                vals = [fn(x) for x in xs]
                for a in range(4):
                    cols.append([(pow(x, a, p) * v) % p for x, v in zip(xs, vals)])
            rows = [[cols[c][r] for c in range(len(cols))] for r in range(len(xs))]
            rk, ns = rref_nullspace(rows, p)
            assert len(ns) == expected_null, f"Unexpected nullity at p={p}, n={n}: {len(ns)}"
            if n == 3:
                rk3, nu3 = rk, len(ns)
            else:
                rk4, nu4 = rk, len(ns)

        # Also check weight 4 with ALL lower-weight S_3-orbit products, deg <= 2 (33 cols)
        specs = [
            lambda x, p=p: finite_polylog(4, x, p),
            lambda x, p=p: finite_polylog(4, (1 - x) % p, p),
            lambda x, p=p: finite_polylog(4, ((x - 1) * pow(x, -1, p)) % p, p),
            lambda x, p=p: (finite_polylog(1, x, p) * finite_polylog(3, x, p)) % p,
            lambda x, p=p: (finite_polylog(1, x, p) * finite_polylog(3, (1 - x) % p, p)) % p,
            lambda x, p=p: (finite_polylog(1, x, p) * finite_polylog(3, ((x - 1) * pow(x, -1, p)) % p, p)) % p,
            lambda x, p=p: pow(finite_polylog(2, x, p), 2, p),
            lambda x, p=p: (pow(finite_polylog(1, x, p), 2, p) * finite_polylog(2, x, p)) % p,
            lambda x, p=p: pow(finite_polylog(1, x, p), 4, p),
            lambda x, p=p: finite_polylog(1, x, p),
            lambda x: 1,
        ]
        cols_ext = []
        for fn in specs:
            vals = [fn(x) for x in xs]
            for a in range(3):
                cols_ext.append([(pow(x, a, p) * v) % p for x, v in zip(xs, vals)])
        rows_ext = [[cols_ext[c][r] for c in range(len(cols_ext))] for r in range(len(xs))]
        rk_ext, ns_ext = rref_nullspace(rows_ext, p)
        assert rk_ext == 33 and len(ns_ext) == 0
        print(
            f"  p = {p:2d}:  weight 3 -> rank {rk3}/20 (nullity {nu3}, Mirimanoff (6));  "
            f"weight 4 -> rank {rk4}/20 (nullity {nu4});  "
            f"weight 4 + products (deg<=2) -> rank {rk_ext}/33 (nullity {len(ns_ext)})"
        )

    # Extended degree <= 3 test with all lower-weight products (44 cols) at p = 53, 59
    print("\nBasis B (44 cols): weight 4 + all lower-weight S_3 products, multiplier deg <= 3")
    for p in [53, 59]:
        xs = list(range(2, p))
        specs = [
            lambda x, p=p: finite_polylog(4, x, p),
            lambda x, p=p: finite_polylog(4, (1 - x) % p, p),
            lambda x, p=p: finite_polylog(4, ((x - 1) * pow(x, -1, p)) % p, p),
            lambda x, p=p: (finite_polylog(1, x, p) * finite_polylog(3, x, p)) % p,
            lambda x, p=p: (finite_polylog(1, x, p) * finite_polylog(3, (1 - x) % p, p)) % p,
            lambda x, p=p: (finite_polylog(1, x, p) * finite_polylog(3, ((x - 1) * pow(x, -1, p)) % p, p)) % p,
            lambda x, p=p: pow(finite_polylog(2, x, p), 2, p),
            lambda x, p=p: (pow(finite_polylog(1, x, p), 2, p) * finite_polylog(2, x, p)) % p,
            lambda x, p=p: pow(finite_polylog(1, x, p), 4, p),
            lambda x, p=p: finite_polylog(1, x, p),
            lambda x: 1,
        ]
        cols_b = []
        for fn in specs:
            vals = [fn(x) for x in xs]
            for a in range(4):
                cols_b.append([(pow(x, a, p) * v) % p for x, v in zip(xs, vals)])
        rows_b = [[cols_b[c][r] for c in range(len(cols_b))] for r in range(len(xs))]
        rk_b, ns_b = rref_nullspace(rows_b, p)
        involving_L4 = sum(1 for v in ns_b if any(v[i] != 0 for i in range(12)))
        assert rk_b == 43 and len(ns_b) == 1 and involving_L4 == 0
        print(
            f"  p = {p:2d}:  rank {rk_b}/44 (nullity {len(ns_b)} = L_1 * Mirimanoff (6), "
            f"relations involving L_4: {involving_L4})"
        )


if __name__ == "__main__":
    verify_frobenius_congruences()
    verify_polylog_and_four_term()
    run_rank_tests()
    print("\nALL CHECKS PASSED.")
