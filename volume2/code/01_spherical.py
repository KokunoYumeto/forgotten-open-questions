"""01_spherical.py: verify al-Battani's Ch. 26 example and search rational-degree
solutions of cos(d) = sin(b1)*sin(b2) + cos(b1)*cos(b2)*cos(Delta).
Single-threaded pure Python (stdlib only)."""
import bisect
import math
import sys
from fractions import Fraction

sys.stdout.reconfigure(encoding='utf-8', errors='replace')


def verify_albattani_example():
    # al-Battani, Sabian Zij Ch. 26: Delta = 60 deg, beta_1 = 0 deg, beta_2 = 30 deg, R = 60
    R = 60.0
    sin30 = R * math.sin(math.radians(30))
    sin60 = R * math.sin(math.radians(60))
    gm = sin30 * sin60 / R
    crd_ge = 2.0 * gm
    crd_ab = 2.0 * sin30
    crd_gb = 2.0 * R * math.sin(math.radians(15))
    ag2 = crd_ab * crd_ge + crd_gb * crd_gb
    ag = math.sqrt(ag2)
    d_deg = 2.0 * math.degrees(math.asin(ag / (2.0 * R)))
    d_cos = math.degrees(math.acos(math.cos(math.radians(30)) * math.cos(math.radians(60))))
    assert abs(d_deg - d_cos) < 1e-12
    deg = int(d_deg)
    mins = (d_deg - deg) * 60.0
    secs = (mins - int(mins)) * 60.0
    print(f"al-Battani Ch. 26 example (Delta=60, b1=0, b2=30):")
    print(f"  crd(AB)={crd_ab:.4f}, crd(GE)={crd_ge:.4f}, crd(GB)={crd_gb:.4f}, AG={ag:.4f}")
    print(f"  exact d = {d_deg:.6f} deg = {deg} deg {int(mins)}' {secs:.1f}\" (al-Battani wrote 64 deg 19')")


def verify_product_to_sum():
    for b1, b2, D in [(0.3, 0.7, 1.1), (-0.4, 0.9, 2.3), (0.5, 0.5, 1.0)]:
        lhs = 4.0 * (math.sin(b1) * math.sin(b2) + math.cos(b1) * math.cos(b2) * math.cos(D))
        rhs = (
            2.0 * math.cos(b1 - b2)
            - 2.0 * math.cos(b1 + b2)
            + math.cos(b1 - b2 + D)
            + math.cos(b1 - b2 - D)
            + math.cos(b1 + b2 + D)
            + math.cos(b1 + b2 - D)
        )
        assert abs(lhs - rhs) < 1e-12
    print("7-cosine product-to-sum identity verified.")


def search_grid(N, include_degenerate_3cos=False):
    """Search angles k*pi/N (with d allowed in j*pi/(2N)) excluding trivial cases:
    pole (|b_i|=90), Delta in {0, 180}, b1=b2=0, or (b1=0 and Delta=90)."""
    M = 2 * N
    cN = [math.cos(k * math.pi / N) for k in range(N + 1)]
    sN = [math.sin(k * math.pi / N) for k in range(N + 1)]
    cM = [math.cos(j * math.pi / M) for j in range(M + 1)]
    neg_cM = [-x for x in cM]
    half = (N - 1) // 2
    hits = set()
    start_b1 = 0 if include_degenerate_3cos else 1
    for b1 in range(start_b1, half + 1):
        sb1, cb1 = sN[b1], cN[b1]
        if b1 == 0:
            b2_list = range(1, half + 1)
        else:
            b2_list = list(range(-half, -b1 + 1)) + list(range(b1, half + 1))
        for b2 in b2_list:
            sb2 = sN[b2] if b2 >= 0 else -sN[-b2]
            cb2 = cN[abs(b2)]
            base = sb1 * sb2
            prod = cb1 * cb2
            for D in range(1, N):
                if b1 == 0 and 2 * D == N:
                    continue
                if not include_degenerate_3cos and 2 * D == N:
                    continue
                val = base + prod * cN[D]
                idx = bisect.bisect_left(neg_cM, -val)
                for j in (idx - 1, idx, idx + 1):
                    if 0 <= j <= M and abs(cM[j] - val) < 1e-11:
                        hits.add((
                            Fraction(180 * b1, N),
                            Fraction(180 * b2, N),
                            Fraction(180 * D, N),
                            Fraction(180 * j, M),
                        ))
    return sorted(hits)


if __name__ == '__main__':
    verify_albattani_example()
    verify_product_to_sum()
    whole = search_grid(180, include_degenerate_3cos=True)
    print(f"Whole-degree nontrivial solutions (0<=b1<=|b2|<90, 1<=D<=179): {len(whole)}")
    for b1, b2, D, d in whole:
        print(f"  b1={b1} deg, b2={b2} deg, Delta={D} deg -> d={d} deg")
    for N in (12, 15, 24, 30, 42, 60, 90, 120, 180):
        gen = search_grid(N, include_degenerate_3cos=False)
        print(f"Genuine 7-cosine search at step {Fraction(180, N)} deg (N={N}): {len(gen)} hits")
