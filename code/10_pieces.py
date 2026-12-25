"""Question 10. Jessen's six pieces and Gerling's twelve, checked on random tetrahedra; the drawings of the two pages.
python 10_pieces.py          prints the check; with the word  tikz  it prints the drawings"""
import sys, itertools, numpy as np

def vol(*p): p = np.array(p, float); return np.linalg.det(p[1:] - p[0]) / 6
def foot(P, a, b, c): n = np.cross(b - a, c - a); return P - n * np.dot(P - a, n) / np.dot(n, n)
def rest(*i): return [j for j in range(4) if j not in i]

def insphere(T):
    "centre of the inscribed sphere and its four points of contact"
    a = [np.linalg.norm(np.cross(T[j] - T[i], T[k] - T[i])) for i, j, k in (rest(0), rest(1), rest(2), rest(3))]
    I = np.array(a) @ T / sum(a); return I, [foot(I, *T[rest(i)]) for i in range(4)]

def six(T):
    "for every edge: the two mirror-image halves (I, A, B, F) of its piece"
    I, F = insphere(T); return {(i, j): [(I, T[i], T[j], F[k]) for k in rest(i, j)] for i, j in itertools.combinations(range(4), 2)}

def twelve(T):
    "Gerling: signed volumes of the twelve pyramids (O, K, A, B)"
    O = np.linalg.solve(2 * (T[1:] - T[0]), (T[1:]**2).sum(1) - (T[0]**2).sum()); out = []
    for i in range(4):
        f = rest(i); K = foot(O, *T[f]); s = np.sign(vol(*T[f], T[i]))
        out += [s * vol(T[f[q]], T[f[(q + 1) % 3]], K, O) for q in range(3)]
    return O, out

if __name__ == '__main__' and 'tikz' not in sys.argv:
    rng = np.random.default_rng(1844); n = good = 0
    while n < 10000:
        T = rng.normal(size=(4, 3)); V = abs(vol(*T))
        if V < .01: continue
        n += 1; I, F = insphere(T); total = 0
        for (i, j), (h1, h2) in six(T).items():
            m = np.cross(T[j] - T[i], I - T[i]); m /= np.linalg.norm(m)             # the plane through the edge and I
            assert np.allclose(h1[3] - 2 * m * np.dot(h1[3] - I, m), h2[3])         # reflects one point of contact into the other
            total += abs(vol(*h1)) + abs(vol(*h2))
        assert abs(total - V) < 1e-9 * max(1, V)                                    # the six pieces fill the tetrahedron
        O, w = twelve(T); assert abs(sum(w) - V) < 1e-6 * max(1, np.linalg.norm(O)**3); good += min(w) > 0
    print(n, 'random tetrahedra (corners normally distributed): the six pieces are right for all of them;')
    print('all twelve pyramids of Gerling are positive for', good)
    T = np.array([[0, 0, 0], [4, 0, 0], [1, 3, 0], [1, 1, 3]], float)
    print('corners (0,0,0), (4,0,0), (1,3,0), (1,1,3), volume', round(abs(vol(*T)), 6))
    for e, h in six(T).items(): print('  edge', e, 'length %.4f' % np.linalg.norm(T[e[0]] - T[e[1]]), 'volume of its piece %.4f' % sum(abs(vol(*x)) for x in h))

# ---- the drawings (TikZ) ----
COL = ['red!30', 'orange!35', 'yellow!45', 'green!28', 'cyan!28', 'blue!25']
def view(az, el):
    a, e = np.radians(az), np.radians(el); d = np.array([np.cos(e) * np.cos(a), np.cos(e) * np.sin(a), np.sin(e)])      # towards the eye
    r = np.array([-np.sin(a), np.cos(a), 0]); return r, np.cross(d, r), d
def pt(P, w, s=1.0, o=(0, 0)): return '(%.3f,%.3f)' % (s * P @ w[0] + o[0], s * P @ w[1] + o[1])

def exploded(T, w, s, o, gap=.75):
    I, F = insphere(T); tri = []; light = np.array([0, .4, .9]); light = light / np.linalg.norm(light); L = light[0] * w[0] + light[1] * w[1] + light[2] * w[2]
    for c, ((i, j), h) in enumerate(six(T).items()):
        P = [I, T[i], T[j], h[0][3], h[1][3]]; m = sum(P) / 5; shift = gap * (m - I) / np.linalg.norm(m - I); near = (m + shift) @ w[2]
        for f in ((1, 2, 3), (1, 2, 4), (0, 1, 3), (0, 1, 4), (0, 2, 3), (0, 2, 4)):
            q = [P[x] + shift for x in f]; k = 4 if 3 in f else 3; n = np.cross(q[1] - q[0], q[2] - q[0]); n /= np.linalg.norm(n)
            inner = P[[x for x in range(3) if x not in f][0]] + shift                    # the third corner of the plane of symmetry: a point of this half
            if n @ (inner - q[0]) > 0: n = -n
            if n @ w[2] > 0: tri.append((sum(q) @ w[2] / 3, COL[c], int(100 * (.62 + .38 * max(0, n @ L))), q))
    return ['\\filldraw[fill=%s!white!%d!black,draw=black!70,line width=.25pt,line join=round] %s--%s--%s--cycle;' % ((c, g) + tuple(pt(x, w, s, o) for x in q)) for z, c, g, q in sorted(tri, key=lambda t: t[0])]

def gerling(T, w, s, o, f):
    O = np.linalg.solve(2 * (T[1:] - T[0]), (T[1:]**2).sum(1) - (T[0]**2).sum()); r = rest(f); K = foot(O, *T[r]); A, B = T[r[0]], T[r[1]]; out = []
    vis = {i: (lambda n, q: (n if n @ (T[i] - T[q[0]]) < 0 else -n) @ w[2] > 0)(np.cross(T[rest(i)[1]] - T[rest(i)[0]], T[rest(i)[2]] - T[rest(i)[0]]), rest(i)) for i in range(4)}
    for i, j in itertools.combinations(range(4), 2): out.append('\\draw[line width=.7pt%s] %s--%s;' % ('' if any(vis[k] for k in rest(i, j)) else ',densely dashed,line width=.35pt', pt(T[i], w, s, o), pt(T[j], w, s, o)))
    for q in ((O, K, A), (O, K, B), (O, A, B), (K, A, B)): out.append('\\filldraw[fill=ink!25,fill opacity=.45,draw=ink,line width=.5pt,line join=round] ' + '--'.join(pt(x, w, s, o) for x in q) + '--cycle;')
    for i in r[2:] + [f]: out.append('\\draw[black!55,line width=.3pt,densely dotted] %s--%s;' % (pt(O, w, s, o), pt(T[i], w, s, o)))
    out.append('\\draw[black!55,line width=.3pt,densely dotted] %s--%s;' % (pt(K, w, s, o), pt(T[r[2]], w, s, o)))
    for P, n, a in [(T[r[0]], 'A', 'below'), (T[r[1]], 'B', 'below'), (T[r[2]], 'C', 'right'), (T[f], 'D', 'above right'), (O, 'O', 'right'), (K, 'K', 'above left')]: out.append('\\fill %s circle(.8pt) node[%s=0pt,font=\\scriptsize]{$%s$};' % (pt(P, w, s, o), a, n))
    return out

def triangle(P, s, o, t=(1, 1)):
    "the three kites of a triangle"
    P = np.array(P, float) * t; a = np.array([np.linalg.norm(P[(i + 1) % 3] - P[(i + 2) % 3]) for i in range(3)]); I = a @ P / a.sum(); out = []
    F = [P[(i + 1) % 3] + (P[(i + 2) % 3] - P[(i + 1) % 3]) * ((I - P[(i + 1) % 3]) @ (P[(i + 2) % 3] - P[(i + 1) % 3])) / a[i]**2 for i in range(3)]
    for i in range(3): out.append('\\filldraw[fill=%s,draw=black!70,line width=.35pt,line join=round] %s;' % (COL[(0, 2, 4)[i]], '--'.join('(%.3f,%.3f)' % tuple(s * q + o) for q in (P[i], F[(i + 1) % 3], I, F[(i + 2) % 3])) + '--cycle'))
    return out

if __name__ == '__main__' and 'tikz' in sys.argv:
    T = np.array([[0, 0, 0], [4, 0, 0], [1, 3, 0], [1, 1, 3]], float); M = T * [-1, 1, 1]
    print('% exploded'); print('\n'.join(exploded(T, view(-60, 22), .72, (0, 0), .55) + exploded(M, view(-120, 22), .72, (6.6, 0), .55)))
    print('% triangle'); print('\n'.join(triangle([[0, 0], [3, 0], [.8, 1.75]], .8, np.array([7.6, .2])) + triangle([[0, 0], [3, 0], [.8, 1.75]], .8, np.array([13, .2]), (-1, 1))))
    G = np.array([[0, 0, 0], [4, 0, 0], [1.7, 3.6, 0], [1.9, 1.3, 3.4]]); assert min(twelve(G)[1]) > 0
    print('% gerling'); print('\n'.join(gerling(G, view(-66, 33), .95, (0, 0), 2)))
