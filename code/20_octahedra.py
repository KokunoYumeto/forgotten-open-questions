"""Minkowski's densest lattice packing of octahedra (1904), in whole numbers, and a search beyond lattices.
Octahedron: |x| + |y| + |z| <= 3, volume 36. Two parallel copies do not overlap exactly when their centres have distance >= 6 in the sum of the
absolute values. If the centres are the points of a lattice of determinant 38, the density is 36/38 = 18/19.

    python 20_octahedra.py                     the eight lattices, Minkowski's own formulas, the sections      (some seconds)
    python 20_octahedra.py 2,75 3,113 9,341    all periodic parallel packings with k octahedra in a period of volume D, centres at whole points

Written by Claude Opus 5.6 (Anthropic) at effort high, 24 December 2026. CC0."""
import itertools, sys, time
from fractions import Fraction as Q

norm = lambda v: sum(map(abs, v))
BALL = [v for v in itertools.product(range(-6, 7), repeat=3) if any(v) and norm(v) <= 6]
NEAR = [v for v in BALL if norm(v) <= 5]


def lattices(D):
    """all sublattices of Z^3 of index D, rows (a,b,c), (0,d,e), (0,0,f)"""
    for a in range(1, D + 1):
        if D % a: continue
        for d in range(1, D//a + 1):
            if (D//a) % d: continue
            f = D//a//d
            for b in range(d):
                for c in range(f):
                    for e in range(f): yield a, b, c, d, e, f


def reduce(v, L):
    a, b, c, d, e, f = L; x, y, z = v
    q = x//a; x -= q*a; y -= q*b; z -= q*c; q = y//d; y -= q*d; z -= q*e
    return x, y, z % f


def hnf(R):
    R = [list(r) for r in R]
    for c in range(3):
        while True:
            p = min((r for r in range(c, 3) if R[r][c]), key=lambda r: abs(R[r][c])); R[c], R[p] = R[p], R[c]
            for r in range(c + 1, 3):
                q = R[r][c]//R[c][c]; R[r] = [u - q*w for u, w in zip(R[r], R[c])]
            if not any(R[r][c] for r in range(c + 1, 3)): break
        if R[c][c] < 0: R[c] = [-u for u in R[c]]
    for c in (1, 2):
        for r in range(c):
            q = R[r][c]//R[c][c]; R[r] = [u - q*w for u, w in zip(R[r], R[c])]
    return R[0][0], R[0][1], R[0][2], R[1][1], R[1][2], R[2][2]


def eight():
    for D in range(30, 39):
        good = [L for L in lattices(D) if all(reduce(v, L) != (0, 0, 0) for v in NEAR)]
        print('determinant %d: %d of %d lattices keep the octahedra apart' % (D, len(good), sum(1 for _ in lattices(D))))
    for L in good:
        eq = next((g, h) for g in range(38) for h in range(38) if all((r[0] + g*r[1] + h*r[2]) % 38 == 0 for r in (L[:3], (0,) + L[3:5], (0, 0, L[5]))))
        print('   x + %2dy + %2dz = 0 (mod 38), neighbours that touch: %d' % (*eq, sum(1 for v in BALL if norm(v) == 6 and reduce(v, L) == (0, 0, 0))))
    # Minkowski 1907, p. 104: -xi+eta+zeta, xi-eta+zeta, xi+eta-zeta, -xi-eta-zeta = X-2Y/3, Y-2Z/3, -2X/3+Z, -(X+Y+Z)/3, for the octahedron of half the size 1/2
    own = set()
    F = [tuple(map(Q, f)) for f in ((1, '-2/3', 0), (0, 1, '-2/3'), ('-2/3', 0, 1), ('-1/3',)*3)]
    for p in itertools.permutations(F):
        R = []
        for i in range(3):
            A, B, C, E = (f[i] for f in p); assert A + B + C + E == 0
            w = [3*(B + C), 3*(A + C), 3*(A + B)]; assert all(t.denominator == 1 for t in w)      # (xi, eta, zeta), six times as large
            R.append([int(t) for t in w])
        own.add(hnf(R))
    print('Minkowski\'s formulas in all 24 orders give', len(own), 'lattices; the same eight:', own == set(good))


def sections():
    c = [v for v in itertools.product(range(-50, 51), range(-50, 51), range(-3, 4)) if (v[0] + 7*v[1] + 11*v[2]) % 38 == 0 and 0 <= v[0] < 38 and 0 <= v[1] < 38]
    for h in (Q(0), Q(1, 4), Q(1, 2)):
        r = sorted((3 - abs(h - v[2]) for v in c if abs(h - v[2]) < 3), reverse=True)
        print('height %s: covered share of the plane %s' % (h, sum(2*t*t for t in r)/38**2), 'squares |x|+|y| <= r with r =', ', '.join(str(t) for t in sorted(set(r), reverse=True)))


def search(k, D):
    """Is there a set of k centres modulo some lattice of index D? Period lattices are taken up to the symmetries of the octahedron."""
    t = time.time(); seen = set(); lat = found = 0; best = 1
    SYM = [(p, s) for p in itertools.permutations(range(3)) for s in ((1, 1, 1), (1, 1, -1), (1, -1, 1), (1, -1, -1))]
    for L in lattices(D):
        if L in seen or any(reduce(v, L) == (0, 0, 0) for v in NEAR): continue
        a, b, c, d, e, f = L; lat += 1
        for p, s in SYM: seen.add(hnf([[r[p[i]]*s[i] for i in range(3)] for r in ((a, b, c), (0, d, e), (0, 0, f))]))
        bad = {reduce(v, L) for v in NEAR} | {(0, 0, 0)}
        P = [v for v in itertools.product(range(a), range(d), range(f)) if v not in bad]; n = len(P); adj = [0]*n
        for i in range(n):
            for j in range(i):
                if reduce([u - w for u, w in zip(P[i], P[j])], L) not in bad: adj[i] |= 1 << j; adj[j] |= 1 << i

        def grow(cand, size):                     # largest clique, with a greedy colouring as bound
            nonlocal best
            best = max(best, size + 1)
            if size >= k - 1: return True
            U = cand; order = []; col = 0
            while U:
                col += 1; R = U
                while R:
                    j = (R & -R).bit_length() - 1; R &= ~(1 << j) & ~adj[j]; U &= ~(1 << j); order.append((j, col))
            for j, cl in reversed(order):
                if size + cl < k - 1: return False
                if grow(cand & adj[j], size + 1): return True
                cand &= ~(1 << j)
            return False
        found += grow((1 << n) - 1, 0)
    print('k = %d, D = %d, density would be %.5f: %d of %d period lattices admit it; most octahedra found: %d   (%.0f s)' % (k, D, 36*k/D, found, lat, best, time.time() - t), flush=True)


if __name__ == '__main__':
    if sys.argv[1:]:
        for a in sys.argv[1:]: search(*map(int, a.split(',')))
    else: eight(); sections()
