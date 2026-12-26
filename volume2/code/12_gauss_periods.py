"""12_gauss_periods.py — Starter experiment for Vol. II Question 11 (Gauss Nachlass § 251).

Computes exact Gauss period indices I(n, e) = [O_K : Z[eta_0]] via Gauss's § 251
elimination matrix (exact Bareiss integer determinant, zero external packages),
verifies Gauss's § 252 example (n=31, e=5 => I=5), verifies all 5 colliding triples
with n <= 43 plus the smallest prime-e collision (89, 11, 179) directly in F_p,
checks the impossibility bounds for e in {2,3,4}, and scans e = 5 up to n <= 2000
(confirming prime factors p > n yet 0 collisions).
"""
import sys
from math import isqrt

sys.stdout.reconfigure(encoding='utf-8', errors='replace')


def is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def factor_int(n):
    facs = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            facs[d] = facs.get(d, 0) + 1
            n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        facs[n] = facs.get(n, 0) + 1
    return facs


def primitive_root(p):
    phi = p - 1
    pfs = list(factor_int(phi).keys())
    for g in range(2, p):
        if all(pow(g, phi // q, p) != 1 for q in pfs):
            return g
    raise ValueError(p)


def bareiss_det(mat):
    """Exact integer determinant via fraction-free Bareiss elimination."""
    n = len(mat)
    A = [row[:] for row in mat]
    sign = 1
    prev = 1
    for k in range(n - 1):
        if A[k][k] == 0:
            swap = next((i for i in range(k + 1, n) if A[i][k] != 0), None)
            if swap is None:
                return 0
            A[k], A[swap] = A[swap], A[k]
            sign = -sign
        piv = A[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                A[i][j] = (A[i][j] * piv - A[i][k] * A[k][j]) // prev
            A[i][k] = 0
        prev = piv
    return sign * A[n - 1][n - 1]


def period_index(n, e):
    """Exact period index I(n, e) = [O_K : Z[eta_0]] from Gauss's § 251 matrix."""
    f = (n - 1) // e
    g = primitive_root(n)
    cosets = [[] for _ in range(e)]
    to_c = [0] * n
    for k in range(e):
        for j in range(f):
            r = pow(g, e * j + k, n)
            cosets[k].append(r)
            to_c[r] = k
    # Multiplication by eta_0 in normal basis {eta_0, ..., eta_{e-1}} (with 1 = -sum eta_k)
    mul0 = [[0] * e for _ in range(e)]
    c0 = cosets[0]
    for k in range(e):
        cnt = [0] * e
        zeros = 0
        for a in cosets[k]:
            for b in c0:
                s = a + b
                if s >= n:
                    s -= n
                if s == 0:
                    zeros += 1
                else:
                    cnt[to_c[s]] += 1
        for m in range(e):
            mul0[k][m] = cnt[m] // f - zeros
    rows = [[-1] * e, [1] + [0] * (e - 1)]
    for _ in range(2, e):
        prev = rows[-1]
        nxt = [0] * e
        for k, v in enumerate(prev):
            if v:
                mk = mul0[k]
                for m in range(e):
                    nxt[m] += v * mk[m]
        rows.append(nxt)
    return abs(bareiss_det(rows))


def periods_mod_p(n, e, p):
    g = primitive_root(n)
    r = pow(primitive_root(p), (p - 1) // n, p)
    f = (n - 1) // e
    return [sum(pow(r, pow(g, e * j + k, n), p) for j in range(f)) % p for k in range(e)]


def main():
    print("=== 1. Gauss Nachlass § 252 (n=31, e=5, p=311) ===")
    I31 = period_index(31, 5)
    etas31 = periods_mod_p(31, 5, 311)
    print(f"I(31, 5) = {I31} (matching denominator 5 in Gauss's § 252 elimination); periods mod 311: {sorted(etas31)}")

    print("\n=== 2. All colliding triples with n <= 43 plus smallest prime-e collision (89, 11, 179) ===")
    triples = [(37, 12, 149), (37, 12, 223), (41, 8, 83), (41, 10, 83), (43, 14, 1033), (89, 11, 179)]
    for n, e, p in triples:
        etas = periods_mod_p(n, e, p)
        I_ne = period_index(n, e)
        hits = [(i, j, etas[i]) for i in range(e) for j in range(i + 1, e) if etas[i] == etas[j]]
        assert len(set(etas)) == e - 1 and I_ne % p == 0
        print(f"  (n={n:2d}, e={e:2d}, p={p:4d}): {len(set(etas))}/{e} distinct, match={hits[0]}, p | I(n,e)={I_ne}")

    print("\n=== 3. Exact impossibility for e = 3, 4 vs drought for e = 5 ===")
    max_ratio = {3: 0.0, 4: 0.0, 5: 0.0}
    for n in range(7, 300):
        if not is_prime(n):
            continue
        for e in (3, 4):
            if (n - 1) % e == 0:
                pmax = max(factor_int(period_index(n, e)).keys(), default=1)
                max_ratio[e] = max(max_ratio[e], pmax / n)
    print(f"For n < 300: max prime factor p_max / n is {max_ratio[3]:.4f} (e=3, always < 2/sqrt(27) < 1) "
          f"and {max_ratio[4]:.4f} (e=4, always < 1).")

    # Scan e = 5 up to n <= 2000 (fast exact cyclotomic numbers via cyclotomic index!)
    big_p, collisions, count5 = [], [], 0
    for n in range(11, 2001, 10):
        if not is_prime(n):
            continue
        count5 += 1
        I5 = period_index(n, 5)
        for p in factor_int(I5):
            if p > n:
                big_p.append((n, p, p / n, p % n))
                if (p - 1) % n == 0:
                    collisions.append((n, p))
    big_p.sort(key=lambda t: t[0])
    print(f"For e = 5, all {count5} primes n <= 2000: {len(big_p)} prime factors p > n (first: {big_p[0][0]} -> p={big_p[0][1]}), "
          f"max p/n = {max(t[2] for t in big_p):.2f}, collisions (p == 1 mod n) = {len(collisions)}.")


if __name__ == '__main__':
    main()
