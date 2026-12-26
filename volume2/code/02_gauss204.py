"""02_gauss204.py: exact Gauss Disquisitiones Arithmeticae Arts. 183, 186, 196, 203-204.
Verifies Gauss's own examples, refutes his |e| <= 1 heuristic at D=3 (m=1) and D=5 (m=2),
and measures the optimal Pell exponent e across random equivalent pairs.
Single-threaded pure Python (stdlib only)."""
import math
import random
import sys

sys.stdout.reconfigure(encoding='utf-8', errors='replace')


def mm(A, B):
    return (
        (A[0][0] * B[0][0] + A[0][1] * B[1][0], A[0][0] * B[0][1] + A[0][1] * B[1][1]),
        (A[1][0] * B[0][0] + A[1][1] * B[1][0], A[1][0] * B[0][1] + A[1][1] * B[1][1]),
    )


def minv(A):
    det = A[0][0] * A[1][1] - A[0][1] * A[1][0]
    assert det in (1, -1)
    return ((det * A[1][1], -det * A[0][1]), (-det * A[1][0], det * A[0][0]))


def apply_form(f, M):
    a, b, c = f
    al, be = M[0]
    ga, de = M[1]
    return (
        a * al * al + 2 * b * al * ga + c * ga * ga,
        a * al * be + b * (al * de + be * ga) + c * ga * de,
        a * be * be + 2 * b * be * de + c * de * de,
    )


def is_reduced(a, b, c, D):
    sD = math.isqrt(D)
    return 0 < b <= sD and (sD - b) < abs(a) <= (sD + b) and b * b - a * c == D


def gauss_step(a, b, c, D):
    """Right neighbor of (a, b, c) per Gauss Art. 183: sqrt(D) - |c| < b' < sqrt(D)."""
    sD = math.isqrt(D)
    ap = c
    bp = sD - ((sD + b) % abs(ap))
    cp = (bp * bp - D) // ap
    k = (b + bp) // c
    return (ap, bp, cp), ((0, -1), (1, k))


def reduce_art183(f):
    D = f[1] * f[1] - f[0] * f[2]
    M = ((1, 0), (0, 1))
    seq = [f]
    if is_reduced(*f, D):
        return seq, M
    cur = f
    while True:
        cur, S = gauss_step(*cur, D)
        M = mm(M, S)
        seq.append(cur)
        if abs(cur[2]) >= abs(cur[0]):
            assert is_reduced(*cur, D)
            return seq, M


def transform_art196(phi, Phi):
    D = phi[1] * phi[1] - phi[0] * phi[2]
    assert Phi[1] * Phi[1] - Phi[0] * Phi[2] == D
    s1, M1 = reduce_art183(phi)
    s2, M2 = reduce_art183(Phi)
    Mp = ((1, 0), (0, 1))
    cur = s1[-1]
    sp = [cur]
    while cur != s2[-1]:
        cur, S = gauss_step(*cur, D)
        Mp = mm(Mp, S)
        sp.append(cur)
        if cur == s1[-1]:
            return None
    M0 = mm(mm(M1, Mp), minv(M2))
    assert apply_form(phi, M0) == Phi
    return M0, s1, sp, s2


def fund_pell(D, m):
    u = 1
    while True:
        t2 = D * u * u + m * m
        t = math.isqrt(t2)
        if t * t == t2:
            return t, u
        u += 1


def automorph(phi, t, u, m):
    a, b, c = phi
    return (((t - b * u) // m, (-c * u) // m), ((a * u) // m, (t + b * u) // m))


def norms(M):
    v = [M[0][0], M[0][1], M[1][0], M[1][1]]
    return sum(x * x for x in v), max(abs(x) for x in v), sum(abs(x) for x in v)


def best_exponent(phi, M0, t1, u1, m):
    U = automorph(phi, t1, u1, m)
    Ui = automorph(phi, t1, -u1, m)
    best_e, best_v = 0, norms(M0)[0]
    for sgn, S in ((1, U), (-1, Ui)):
        cur = M0
        for step in range(1, 20):
            cur = mm(S, cur)
            v = norms(cur)[0]
            if v < best_v:
                best_v, best_e = v, sgn * step
            elif v > best_v * 10:
                break
    return best_e


if __name__ == '__main__':
    # 1. Verify Gauss's own examples
    s29, _ = reduce_art183((67, 97, 140))
    print("Art. 183 (D=29):", s29)
    M79p, _, _, _ = transform_art196((129, 92, 65), (42, -59, 81))
    M79i = ((M79p[0][0], -M79p[0][1]), (M79p[1][0], -M79p[1][1]))
    U79 = automorph((129, 92, 65), 80, -9, 1)
    M79_imp = mm(U79, M79i)
    print(f"Art. 196/204 (D=79): M0={M79i} (Frob^2={norms(M79i)[0]}), t=80,u=-9 -> {M79_imp} (Frob^2={norms(M79_imp)[0]})")

    # 2. Explicit |e| = 2 counterexamples to Gauss's |e| <= 1 heuristic
    for label, D, m, phi, Phi in [
        ("D=3, m=1 (primitive)", 3, 1, (-3, 3, -2), (1, -5, 22)),
        ("D=3, m=1 (swapped)", 3, 1, (1, -5, 22), (-3, 3, -2)),
        ("D=5, m=2 (imprimitive)", 5, 2, (-10, 5, -2), (2, -7, 22)),
    ]:
        t1, u1 = fund_pell(D, m)
        M0, s1, sp, s2 = transform_art196(phi, Phi)
        U = automorph(phi, t1, u1, m)
        Ui = automorph(phi, t1, -u1, m)
        print(f"\n=== {label}: phi={phi}, Phi={Phi}, (t',u')=({t1},{u1}) ===")
        print(f"  Art. 183(phi)={s1} | period={sp} | Art. 183(Phi)={s2}")
        for e in range(-3, 4):
            Me = M0
            for _ in range(abs(e)):
                Me = mm(U if e > 0 else Ui, Me)
            assert apply_form(phi, Me) == Phi
            f2, mx, l1 = norms(Me)
            print(f"  e={e:+d}: M={Me}  ||M||_F^2={f2}, max={mx}, L1={l1}")

    # 3. Random trials across small discriminants
    print("\nRandom trials (2000 equivalent pairs each):")
    rng = random.Random(2026)
    for D, base, m in [(5, (2, 1, -2), 2), (3, (1, 1, -2), 1), (2, (1, 1, -1), 1), (8, (1, 2, -4), 1), (15, (1, 3, -6), 1), (79, (10, 7, -3), 1)]:
        t1, u1 = fund_pell(D, m)
        hist = {}
        for _ in range(2000):
            def rsl2():
                M = ((1, 0), (0, 1))
                for _ in range(rng.randint(1, 8)):
                    k = rng.randint(-6, 6)
                    M = mm(M, ((1, k), (0, 1)) if rng.random() < 0.5 else ((1, 0), (k, 1)))
                return M
            phi = apply_form(base, rsl2())
            Phi = apply_form(base, rsl2())
            M0, _, _, _ = transform_art196(phi, Phi)
            e = best_exponent(phi, M0, t1, u1, m)
            hist[e] = hist.get(e, 0) + 1
        print(f"  D={D:2d}, m={m} (t'={t1:2d}, u'={u1}): {dict(sorted(hist.items()))}")
