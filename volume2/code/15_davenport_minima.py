"""15_davenport_minima.py — Starter experiment for Vol. II Question 14 (Minkowski 1896 -> Davenport 1946).

Uses pure-Python LLL lattice reduction and floating-point Fincke-Pohst sphere enumeration
to estimate successive minima lambda_1 <= ... <= lambda_n of symmetric convex
bodies in dimensions n = 3 and n = 4, testing Davenport's conjecture (1946):
    lambda_1 ... lambda_n * vol(K) <= 2^n * delta_L(K) * det(Lambda)
(equivalently anomaly a(K) = sup_Lambda lambda_1...lambda_n Delta(K) / det(Lambda) = 1).
Illustrates Woods's n = 3 theorem on the regular octahedron O_3 (hitting 1.0000 on
Minkowski's 1904 critical lattice), Minkowski's ellipsoid case on B_4 (hitting 1.0000
on D_4), and probes the open n = 4 frontier on the 4D cross-polytope O_4 and bidisk B_2 x B_2.
"""
import sys
import math
import random

sys.stdout.reconfigure(encoding='utf-8', errors='replace')


def dot(u, v):
    return sum(a * b for a, b in zip(u, v))


def det_matrix(rows):
    """Exact-ish Gaussian elimination determinant for small n x n float matrices."""
    n = len(rows)
    A = [r[:] for r in rows]
    det = 1.0
    for k in range(n):
        piv = max(range(k, n), key=lambda i: abs(A[i][k]))
        if abs(A[piv][k]) < 1e-14:
            return 0.0
        if piv != k:
            A[k], A[piv] = A[piv], A[k]
            det = -det
        det *= A[k][k]
        for i in range(k + 1, n):
            f = A[i][k] / A[k][k]
            for j in range(k + 1, n):
                A[i][j] -= f * A[k][j]
    return abs(det)


def gram_schmidt(B):
    n = len(B)
    d = len(B[0])
    Bstar = []
    mu = [[0.0] * n for _ in range(n)]
    norm2 = [0.0] * n
    for i in range(n):
        v = B[i][:]
        for j in range(i):
            m = dot(B[i], Bstar[j]) / norm2[j]
            mu[i][j] = m
            for c in range(d):
                v[c] -= m * Bstar[j][c]
        Bstar.append(v)
        norm2[i] = dot(v, v)
    return Bstar, mu, norm2


def lll_reduce(basis, delta=0.99):
    B = [v[:] for v in basis]
    n = len(B)
    Bstar, mu, norm2 = gram_schmidt(B)
    k = 1
    while k < n:
        for j in range(k - 1, -1, -1):
            if abs(mu[k][j]) > 0.5:
                q = round(mu[k][j])
                B[k] = [a - q * b for a, b in zip(B[k], B[j])]
                Bstar, mu, norm2 = gram_schmidt(B)
        if norm2[k] >= (delta - mu[k][k - 1] ** 2) * norm2[k - 1]:
            k += 1
        else:
            B[k], B[k - 1] = B[k - 1], B[k]
            Bstar, mu, norm2 = gram_schmidt(B)
            k = max(k - 1, 1)
    return B


def lin_indep_rank(vecs):
    """Numerical rank of a list of d-vectors via Gram-Schmidt."""
    ortho = []
    for v in vecs:
        w = v[:]
        for u, un2 in ortho:
            s = dot(w, u) / un2
            w = [a - s * b for a, b in zip(w, u)]
        n2 = dot(w, w)
        if n2 > 1e-18:
            ortho.append((w, n2))
    return len(ortho)


def exact_successive_minima(basis, gauge_fn, c_l2_lower):
    """Estimate successive minima lambda_1 <= ... <= lambda_n for a norm gauge_fn
    satisfying gauge_fn(x) >= c_l2_lower * ||x||_2, via LLL + Fincke-Pohst enumeration."""
    B = lll_reduce(basis)
    n = len(B)
    Bstar, mu, norm2 = gram_schmidt(B)
    # Upper bound on lambda_n from the LLL-reduced basis itself:
    R_gauge = max(gauge_fn(v) for v in B)
    R2_sq = (R_gauge / c_l2_lower) ** 2 * (1.0 + 1e-9)

    cands = []
    z = [0] * n

    def enum_level(k, partial_sq):
        if k < 0:
            if any(z):
                vec = [sum(z[i] * B[i][c] for i in range(n)) for c in range(n)]
                g = gauge_fn(vec)
                if g <= R_gauge * (1.0 + 1e-9):
                    cands.append((g, vec))
            return
        center = -sum(mu[j][k] * z[j] for j in range(k + 1, n))
        rem = R2_sq - partial_sq
        if rem < 0:
            return
        rad = math.sqrt(rem / norm2[k])
        lo = math.ceil(center - rad - 1e-12)
        hi = math.floor(center + rad + 1e-12)
        for val in range(lo, hi + 1):
            z[k] = val
            diff = val - center
            nsq = partial_sq + diff * diff * norm2[k]
            if nsq <= R2_sq:
                enum_level(k - 1, nsq)

    enum_level(n - 1, 0.0)
    cands.sort(key=lambda t: t[0])
    chosen = []
    minima = []
    for g, vec in cands:
        if lin_indep_rank(chosen + [vec]) > len(chosen):
            chosen.append(vec)
            minima.append(g)
            if len(minima) == n:
                break
    return minima


def norm_l1(v):
    return sum(abs(x) for x in v)


def norm_l2(v):
    return math.sqrt(sum(x * x for x in v))


def norm_bidisk(v):
    return max(math.hypot(v[0], v[1]), math.hypot(v[2], v[3]))


def random_lattice(n, rng, stretch=1.0):
    M = [[rng.gauss(0.0, 1.0) for _ in range(n)] for _ in range(n)]
    if stretch != 1.0:
        # Anisotropically stretch coordinate directions to produce skewed successive minima
        scales = [stretch ** (i / (n - 1)) for i in range(n)]
        M = [[M[i][j] * scales[j] for j in range(n)] for i in range(n)]
    return M


def main():
    rng = random.Random(20261226)
    # 1. Minkowski's (1904) critical lattice for the 3D regular octahedron O_3 (|x|+|y|+|z| <= 1):
    #    rows (1/6)*(2,2,2), (1/6)*(-2,3,1), (1/6)*(1,-2,3) have det = 38/216 = 19/108 and lambda_1 = lambda_2 = lambda_3 = 1.
    B_O3_crit = [[2 / 6, 2 / 6, 2 / 6], [-2 / 6, 3 / 6, 1 / 6], [1 / 6, -2 / 6, 3 / 6]]
    lam_crit = exact_successive_minima(B_O3_crit, norm_l1, 1.0)
    det_crit = det_matrix(B_O3_crit)
    print(f"Minkowski 1904 O_3 critical lattice: det = {det_crit:.6f} (19/108 = {19/108:.6f}), "
          f"minima = {[round(x, 6) for x in lam_crit]}, ratio = {math.prod(lam_crit)*(19/108)/det_crit:.6f}")

    # Test 4 bodies across 200 lattices each (100 isotropic + 100 stretched):
    # Note: for O_3, Delta=19/108, vol=4/3, delta_L=18/19.
    # For B_4, Delta=1/2 (D_4), vol=pi^2/2, delta_L=pi^2/16.
    # For O_4 (open!), vol=2/3, best known delta_L >= 0.824858 (Niklas Miller, Aalto Univ., 2025).
    # For B_2 x B_2 (open!), vol=pi^2, product A_2 x A_2 gives delta_L >= pi^2/12 ~ 0.822467.
    cases = [
        ("O_3 (n=3, Woods 1956 proved)", 3, norm_l1, 1.0, 4.0 / 3.0, 18.0 / 19.0, B_O3_crit),
        ("B_4 (n=4, Minkowski proved)", 4, norm_l2, 1.0, math.pi**2 / 2.0, math.pi**2 / 16.0,
         [[1/math.sqrt(2), 1/math.sqrt(2), 0, 0], [1/math.sqrt(2), -1/math.sqrt(2), 0, 0],
          [0, 1/math.sqrt(2), 1/math.sqrt(2), 0], [0, 0, 1/math.sqrt(2), 1/math.sqrt(2)]]),
        ("O_4 (n=4, OPEN)", 4, norm_l1, 1.0, 2.0 / 3.0, 0.824858,
         [[0.5, 0.5, 0, 0], [0.5, -0.5, 0, 0], [0, 0.5, 0.5, 0], [0, 0, 0.5, 0.5]]),
        ("B_2 x B_2 (n=4, OPEN)", 4, norm_bidisk, 1.0 / math.sqrt(2.0), math.pi**2, math.pi**2 / 12.0,
         [[1, 0, 0, 0], [0.5, math.sqrt(3)/2, 0, 0], [0, 0, 1, 0], [0, 0, 0.5, math.sqrt(3)/2]]),
    ]
    print("\nTesting normalised Minkowski product P(K, L) = lam_1...lam_n vol(K) / (2^n det(L)) <= delta_L(K):")
    for name, n, gfn, cl2, vol, dL_ref, spec_lat in cases:
        # Evaluate reference packing lattice separately from 200 random (100 isotropic + 100 skewed) lattices
        det_s = det_matrix(spec_lat)
        lams_s = exact_successive_minima(spec_lat, gfn, cl2)
        P_spec = math.prod(lams_s) * vol / ((2**n) * det_s)
        max_rand = 0.0
        for L in [random_lattice(n, rng, 1.0) for _ in range(100)] + [random_lattice(n, rng, 4.0) for _ in range(100)]:
            detL = det_matrix(L)
            if detL < 1e-8:
                continue
            lams = exact_successive_minima(L, gfn, cl2)
            P = math.prod(lams) * vol / ((2**n) * detL)
            if P > max_rand:
                max_rand = P
        print(f"  {name:30s}: ref_lat P = {P_spec:.5f} | rand max P = {max_rand:.5f} | delta_L >= {dL_ref:.5f}")


if __name__ == '__main__':
    main()
