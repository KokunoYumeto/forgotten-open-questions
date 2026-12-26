"""16_crosspolytope.py: Starter experiment for Vol. II, Question 16
(Minkowski 1904/1907 — critical determinants of lattice crosspolytopes).

Verifies cyclic superlattices Lambda = Z^n + (1/p) Z (a_1, ..., a_n) for the
crosspolytope B_1^n = {x in R^n : sum |x_i| <= 1}:
  - FREE admissible: min_{1 <= k < p} sum_i |k a_i mod_sym p| > p
    (no lattice points in closed B_1^n other than 0 and +-e_i);
  - ORDINARY admissible: min >= p (no nonzero lattice points in open int(B_1^n)).

Checks classical records for n = 3..5, Bantegnie's invalid p = 35 example,
Wang-Xiang-Zhang's Dec 2026 Case-1 n = 6 records (p_6^* = 194, p_6 = 210),
exhaustive cyclic search for n = 3, 4, and asymptotic bounds.
Single-threaded pure Python (stdlib only).
"""
import math
import sys

sys.stdout.reconfigure(encoding="utf-8", errors="replace")


def min_lee_weight(p, vec):
    """Minimum L1 numerator sum_i min(k*a_i mod p, p - (k*a_i mod p)) for 1 <= k < p."""
    best = 10**18
    best_k = None
    for k in range(1, p):
        s = 0
        for a in vec:
            r = (k * a) % p
            s += r if r <= p - r else p - r
        if s < best:
            best = s
            best_k = k
    return best, best_k


def exhaustive_cyclic_max(n, p_limit, free_only=True):
    """Find maximum cyclic index p < p_limit for dimension n (all cyclic generators, including non-coprime)."""
    best_p, best_vec = 1, (0,) * n

    def search_vec(p, start, depth, cur):
        if depth == n:
            if math.gcd(p, *cur) != 1:
                return None
            vec = tuple(cur)
            m, _ = min_lee_weight(p, vec)
            return vec if (m > p if free_only else m >= p) else None
        for v in range(start, p // 2 + 1):
            res = search_vec(p, v, depth + 1, cur + [v])
            if res is not None:
                return res
        return None

    for p in range(2, p_limit):
        vec = search_vec(p, 0, 0, [])
        if vec is not None:
            best_p, best_vec = p, vec
    return best_p, best_vec


def main():
    print("Verification of historical and Dec 2026 cyclic superlattices:")
    cases = [
        ("n=3 Minkowski (1904/1907)", 3, 2, (1, 1, 1)),
        ("n=4 Brunngraber/Wolff/Mordell", 4, 5, (1, 1, 2, 2)),
        ("n=5 Bantegnie (1968) free max", 5, 41, (1, 4, 10, 16, 18)),
        ("n=5 Bantegnie (1968) invalid p=35", 5, 35, (17, 14, 5, 3, 1)),
        ("n=5 Bantegnie (1968) ord max", 5, 48, (1, 4, 7, 13, 23)),
        ("n=6 multiplicative subgroup", 6, 97, (1, 6, 16, 22, 35, 36)),
        ("n=6 Wang-Xiang-Zhang (2026) free", 6, 194, (35, 61, 75, 81, 91, 1)),
        ("n=6 Wang-Xiang-Zhang (2026) ord", 6, 210, (15, 27, 37, 85, 93, 1)),
    ]
    for label, n, p, vec in cases:
        m, k = min_lee_weight(p, vec)
        kind = "FREE" if m > p else ("ORDINARY" if m == p else "INVALID")
        ratio = (p / math.factorial(n)) ** (1.0 / n)
        print(f"  {label:35s} | p={p:3d} | min_num={m:3d} (at k={k:2d}) | {kind:8s} | (p/n!)^(1/n)={ratio:.4f}")

    print("\nExhaustive small-n cyclic free search (all cyclic generators):")
    for n, lim in [(3, 6), (4, 24)]:
        bp, bvec = exhaustive_cyclic_max(n, lim, free_only=True)
        print(f"  n={n}: max cyclic free p = {bp}, witness {bvec}")

    cw_base = 0.5
    bl_base = math.sqrt(2.0 * math.e / (3.0 * math.pi))
    print(f"\nAsymptotic base window for (p_n^* / n!)^(1/n): [{cw_base:.4f}, {bl_base:.4f}]")


if __name__ == "__main__":
    main()
