"""17_configs_n3.py: Starter experiment for Vol. II, Question 17
(Steinitz 1910 & Grunbaum — realizability and rational coordinates of (n_3) configurations).

1. Proves algebraically why Fano (7_3) requires characteristic 2 (forced det = -2).
2. Proves algebraically why Mobius-Kantor (8_3) requires t^2 - t + 1 = 0 (complex, not real).
3. Constructs explicit RATIONAL realizations in Q^2 for Pappus (9_3)_1 and cyclic (9_3)_2,
   verifying exact 3-regular incidences with zero spurious collinearities, while illustrating
   how a generic Martinetti parameter choice hits an irrational quadratic u^2 - 2u - 2 = 0.
Single-threaded pure Python (stdlib only).
"""
from fractions import Fraction as F
import sys

sys.stdout.reconfigure(encoding="utf-8", errors="replace")


def cross3(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def det3(a, b, c):
    return a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0]) + a[2] * (b[0] * c[1] - b[1] * c[0])


def meet(a, b, c, d):
    return cross3(cross3(a, b), cross3(c, d))


def verify_rational_config(name, pts, lines):
    n = len(pts)
    assert len(lines) == n and len(set(pts)) == n
    deg = [0] * n
    expected = set()
    for L in lines:
        assert len(L) == 3 and len(set(L)) == 3
        expected.add(frozenset(L))
        for i in L:
            deg[i] += 1
    assert all(d == 3 for d in deg)
    found = set()
    for i in range(n):
        for j in range(i + 1, n):
            for k in range(j + 1, n):
                p, q, r = pts[i], pts[j], pts[k]
                if (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0]) == 0:
                    found.add(frozenset((i, j, k)))
    assert found == expected, f"{name}: collinear triples mismatch ({len(found)} vs {len(expected)})"
    print(f"  {name}: verified {n} distinct rational points, {n} lines, 0 spurious collinearities.")


def check_fano_obstruction():
    # Fix projective frame P0=(1,0,0), P1=(0,1,0), P3=(0,0,1), P6=(1,1,1)
    # Forced intersections: P2=(1,1,0), P4=(1,0,1), P5=(0,1,1). Remaining line: (2,4,5).
    d = det3((1, 1, 0), (1, 0, 1), (0, 1, 1))
    print(f"Fano (7_3): forced 7th-line determinant = {d} -> realizable only in char(K) = 2.")


def check_mobius_kantor_obstruction():
    # Evaluate forced 8th-line determinant P(t) = det(P5, P6, P7) at three values to recover quadratic
    def eval_det(t):
        P0, P1, P2, P5 = (F(1), F(0), F(0)), (F(0), F(1), F(0)), (F(0), F(0), F(1)), (F(1), F(1), F(1))
        P3 = (F(1), t, F(1))
        P4 = meet(P0, P5, P2, P3)
        P6 = meet(P0, P3, P1, P2)
        P7 = meet(P0, P2, P1, P4)
        return det3(P5, P6, P7)

    vals = [eval_det(F(k)) for k in (0, 1, 2)]
    # P(t) = a t^2 + b t + c with c = vals[0], a+b+c = vals[1], 4a+2b+c = vals[2]
    c = vals[0]
    a = (vals[2] - 2 * vals[1] + vals[0]) / 2
    b = vals[1] - a - c
    disc = b * b - 4 * a * c
    print(f"Mobius-Kantor (8_3): forced 8th-line eq ({a})t^2 + ({b})t + ({c}) = 0 (discriminant {disc} < 0 -> C only, not R).")


def build_pappus_rational():
    def inter2(p1, p2, p3, p4):
        a1, b1 = p2[1] - p1[1], p1[0] - p2[0]
        c1 = a1 * p1[0] + b1 * p1[1]
        a2, b2 = p4[1] - p3[1], p3[0] - p4[0]
        c2 = a2 * p3[0] + b2 * p3[1]
        D = a1 * b2 - a2 * b1
        return ((c1 * b2 - c2 * b1) / D, (a1 * c2 - a2 * c1) / D)

    A0, A1, A2 = (F(0), F(1)), (F(1), F(1)), (F(4), F(1))
    B0, B1, B2 = (F(0), F(0)), (F(2), F(0)), (F(5), F(0))
    C0 = inter2(A1, B2, A2, B1)
    C1 = inter2(A2, B0, A0, B2)
    C2 = inter2(A0, B1, A1, B0)
    pts = [A0, A1, A2, B0, B1, B2, C0, C1, C2]
    lines = [(0, 1, 2), (3, 4, 5), (6, 7, 8), (1, 5, 6), (2, 4, 6), (2, 3, 7), (0, 5, 7), (0, 4, 8), (1, 3, 8)]
    verify_rational_config("Pappus (9_3)_1", pts, lines)
    print(f"    Pappus intersections: C0={C0}, C1={C1}, C2={C2}")


def build_cyclic_9_3_rational():
    # Lines {i, i+1, i+3} mod 9: cycle of 3 mutually inscribed triangles (0,3,6), (1,4,7), (2,5,8)
    # Closure equation in (u, c) is -(c + 1)(u^2 - c u - c) = 0; c = 2 gives irrational u = 1 +- sqrt(3),
    # while rational branch c = u^2 / (u + 1) at u = 2 gives c = 4/3.
    u, c = F(2), F(4, 3)
    Q = [None] * 9
    Q[0], Q[3], Q[6] = (F(1), F(0), F(0)), (F(0), F(1), F(0)), (F(0), F(0), F(1))
    Q[1], Q[4], Q[7] = (F(1), F(1), F(0)), (F(0), F(1), F(1)), (F(1), F(0), c)
    Q[2] = (Q[1][0] + u * Q[4][0], Q[1][1] + u * Q[4][1], Q[1][2] + u * Q[4][2])
    Q[8] = meet(Q[0], Q[2], Q[7], Q[1])
    Q[5] = meet(Q[3], Q[2], Q[4], Q[7])
    assert det3(Q[5], Q[6], Q[8]) == 0
    # Affine projection with line at infinity x + 3y + 5z = 0
    pts = [(x / (x + 3 * y + 5 * z), y / (x + 3 * y + 5 * z)) for (x, y, z) in Q]
    lines = [tuple((i + d) % 9 for d in (0, 1, 3)) for i in range(9)]
    verify_rational_config("Cyclic (9_3)_2 (u=2, c=4/3)", pts, lines)


def main():
    check_fano_obstruction()
    check_mobius_kantor_obstruction()
    print("Explicit rational realizations in Q^2:")
    build_pappus_rational()
    build_cyclic_9_3_rational()
    print("Disjoint union of two Fano planes gives a (14_3) with no real realization (showing why connectedness is needed for Steinitz's n > 10 guess).")


if __name__ == "__main__":
    main()
