"""05_invariants.py: Cayley-Sylvester dimensions of SL_2-invariants and covariants
for binary n-ics (n = 2..11), verification of Eisenstein's binary cubic covariant
syzygy, and lower bounds on low-degree minimal invariants for the open case n = 11.
Single-threaded pure Python (stdlib only)."""
import random
import sys
from functools import lru_cache

sys.stdout.reconfigure(encoding='utf-8', errors='replace')


@lru_cache(None)
def p_box(w, d, n):
    """Partitions of w into at most d parts, each at most n."""
    if w < 0 or w > d * n:
        return 0
    if w == 0:
        return 1
    if d == 0 or n == 0:
        return 0
    return p_box(w, d, n - 1) + p_box(w - n, d - 1, n)


def dim_cov(n, d, r):
    """Dimension of SL_2-covariants of degree d in coeffs and order r in (x, y)."""
    if r < 0 or r > d * n or (d * n - r) % 2 != 0:
        return 0
    w = (d * n - r) // 2
    return p_box(w, d, n) - p_box(w - 1, d, n)


def verify_cubic_covariants():
    # Eisenstein E38: F = a x^3 + 3 b x^2 y + 3 c x y^2 + d y^3, Hessian H (deg 2, order 2)
    rng = random.Random(1847)
    for _ in range(20):
        a, b, c, d, x, y = [rng.randint(-7, 7) for _ in range(6)]
        F = a * x**3 + 3 * b * x**2 * y + 3 * c * x * y**2 + d * y**3
        H = (a * c - b * b) * x**2 + (a * d - b * c) * x * y + (b * d - c * c) * y**2
        T = (
            (a * a * d - 3 * a * b * c + 2 * b**3) * x**3
            + 3 * (a * b * d - 2 * a * c * c + b * b * c) * x**2 * y
            - 3 * (a * c * d - 2 * b * b * d + b * c * c) * x * y**2
            - (a * d * d - 3 * b * c * d + 2 * c**3) * y**3
        )
        Delta = a * a * d * d - 6 * a * b * c * d + 4 * a * c**3 + 4 * b**3 * d - 3 * b * b * c * c
        assert T * T + 4 * H**3 == Delta * F * F
    # Compare bivariate Hilbert series of C[F, H, T, Delta] / (T^2 + 4 H^3 - Delta F^2) to Cayley-Sylvester
    for d in range(11):
        for r in range(3 * d + 1):
            cnt = sum(
                1
                for k in (0, 1)
                for l in range(d // 4 + 1)
                for j in range(d // 2 + 1)
                if (i := d - 2 * j - 3 * k - 4 * l) >= 0 and 3 * i + 2 * j + 3 * k == r
            )
            assert cnt == dim_cov(3, d, r)
    print("Binary cubic syzygy T^2 + 4 H^3 = Delta F^2 and covariant Hilbert series (d <= 10) verified.")


if __name__ == '__main__':
    verify_cubic_covariants()
    print("\ndim Inv_d(n) for binary n-ics (d = 2, 3, 4, 6, 8, 10, 12, 14, 16):")
    degs = [2, 3, 4, 6, 8, 10, 12, 14, 16]
    print("  n | " + " ".join(f"d={d:2d}" for d in degs))
    for n in range(2, 12):
        vals = [dim_cov(n, d, 0) for d in degs]
        print(f" {n:2d} | " + " ".join(f"{v:4d}" for v in vals))

    # Open frontier n = 11: minimal invariant lower bounds in low degrees
    d4, d8, d10, d12, d14 = [dim_cov(11, d, 0) for d in (4, 8, 10, 12, 14)]
    assert all(dim_cov(11, d, 0) == 0 for d in (1, 2, 3, 5, 6, 7, 9, 11, 13))
    print(f"\nOpen binary n=11 (all odd degrees and d=2,6 vanish):")
    print(f"  deg 4:  {d4} minimal generators")
    print(f"  deg 8:  dim={d8}, at most {d4*(d4+1)//2} products from deg 4 -> >= {d8 - d4*(d4+1)//2} new generators")
    print(f"  deg 10: dim={d10}, zero decomposables -> all {d10} are minimal generators")
    print(f"  deg 12: dim={d12}, at most {d4*d8} products (4+8) -> >= {d12 - d4*d8} new generators")
    print(f"  deg 14: dim={d14}, at most {d4*d10} products (4+10) -> >= {d14 - d4*d10} new generators")
    lb = d4 + (d8 - d4*(d4+1)//2) + d10 + (d12 - d4*d8) + (d14 - d4*d10)
    print(f"  total minimal invariants below deg 16: >= {lb}")
