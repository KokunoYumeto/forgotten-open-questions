"""Invariants of the two-dimensional group { exp(sN + tN^2) } on polynomials in x_0..x_{n-1}, where N x_j = x_{j-1} and N x_0 = 0:
in which degrees, and with which weights (x_j has weight j), are NEW generators of the ring of invariants needed?
   python 13_invariants.py n maxdegree        for example  5 12  or  6 14 (seconds), 6 24 (about ten minutes); needs python-flint
An invariant is a polynomial killed by both derivations D: x_j -> x_{j-1} and E: x_j -> x_{j-2}. All ranks are computed modulo one large prime.
Results: n = 3: one generator (degree 1). n = 4: degrees 1, 3. n = 5: degrees 1, 3, 4, 9 and none else up to 12. n = 6: thirty up to degree 24, at least one in
every degree from 3 on. Tevelev (arXiv:2612.09366, Conjecture 1.5) expects that for n = 6 there is no end.
Written by Claude Opus 5.6 (Anthropic), December 2026. CC0."""
import sys, time
from flint import nmod_mat
P = 2147483629
n, top = int(sys.argv[1]), int(sys.argv[2])
def monos(d, w, k=n - 1):                      # exponent vectors (e_0..e_k) of degree d and weight sum j*e_j = w
    if k == 0: return [(d,)] if w == 0 else []
    return [m + (e,) for e in range(min(d, w // k) + 1) for m in monos(d - e, w - k * e, k - 1)]
cache = {}
def M(d, w):
    if (d, w) not in cache: L = monos(d, w); cache[d, w] = (L, {m: i for i, m in enumerate(L)})
    return cache[d, w]
def step(m, j, r):                             # x_j -> x_{j-r} once
    m = list(m); m[j] -= 1; m[j - r] += 1; return tuple(m)
def kernel(d, w):
    L, _ = M(d, w); rows = []; off = 0; ent = {}
    for r in (1, 2):
        if w - r < 0: continue
        T, ix = M(d, w - r)
        for c, m in enumerate(L):
            for j in range(r, n):
                if m[j]: key = (off + ix[step(m, j, r)], c); ent[key] = (ent.get(key, 0) + m[j]) % P
        off += len(T)
    if off == 0: return [{m: 1} for m in L]
    A = nmod_mat(off, len(L), P)
    for (a, b), v in ent.items(): A[a, b] = v
    X, k = A.nullspace()
    return [{L[i]: int(X[i, c]) for i in range(len(L)) if int(X[i, c])} for c in range(k)]
K, gens = {}, []
for d in range(1, top + 1):
    new = []; t = time.time()
    for w in range(0, d * (n - 1) + 1):
        B = kernel(d, w); K[d, w] = B
        if not B: continue
        L, ix = M(d, w); prods = []
        for (dg, wg, g) in gens:
            for f in K.get((d - dg, w - wg), []) if d > dg else []:
                h = {}
                for a, x in g.items():
                    for b, y in f.items(): c = tuple(p + q for p, q in zip(a, b)); h[c] = (h.get(c, 0) + x * y) % P
                prods.append(h)
        def rank(vs):
            if not vs: return 0
            A = nmod_mat(len(vs), len(L), P)
            for i, h in enumerate(vs):
                for m, v in h.items(): A[i, ix[m]] = v
            return A.rank()
        r = rank(prods)
        if r < len(B):
            for b in B:
                if rank(prods + [b]) > r: prods.append(b); r += 1; new.append((d, w, b))
                if r == len(B): break
    gens += new
    print('degree', d, 'new generators', len(new), 'weights', [w for _, w, _ in new], '%.1fs' % (time.time() - t), flush=True)
print('n', n, 'together', len(gens))
