"""A primitive Lie algebra of vector fields in seven variables with polynomial coefficients: sp(4) with isotropy algebra sl(2), which acts
irreducibly on C^4 (binary cubic forms).    python 18_seven.py    prints the ten vector fields and checks them (about a minute; needs sympy).
Coordinates (u1,u2,u3,t,a,b,c): u is a vector of C^3 with the form (u,u) = 2*u1*u3 - u2^2, and (t,a,b,c) stands for a symmetric tensor q on C^3,
   q11 = t, q12 = t*a, q13 = t*b, q22 = 2*t*b, q23 = t*c, q33 = t*(2*a*c - 3*b^2),   which is trace-free and has tr Q^2 = 0 for Q = q*g.
Written by Claude Opus 5.6 (Anthropic), December 2026. CC0."""
import itertools, sympy as sp
X = u1, u2, u3, t, a, b, c = sp.symbols('u1 u2 u3 t a b c')
g = sp.Matrix([[0, 0, 1], [0, -1, 0], [1, 0, 0]])
U = sp.Matrix([u1, u2, u3]); q = t*sp.Matrix([[1, a, b], [a, 2*b, c], [b, c, 2*a*c - 3*b**2]]); Q = q*g
assert sp.expand(Q.trace()) == 0 and sp.expand((Q*Q).trace()) == 0
def field(dU, dq):                                       # velocity of (u, q) -> velocity of the seven coordinates; the division by t leaves no remainder
    dq = dq.applyfunc(sp.expand); dt = dq[0, 0]; out = [sp.expand(x) for x in dU] + [dt]
    for x, y in ((dq[0, 1], a), (dq[0, 2], b), (dq[1, 2], c)):
        z, r = sp.div(sp.Poly(sp.expand(x - y*dt), *X), sp.Poly(t, *X)); assert r.is_zero; out.append(z.as_expr())
    return out
e = [sp.eye(3)[:, i] for i in range(3)]
def wedge(x, y): return x*(y.T*g) - y*(x.T*g)            # the infinitesimal rotation v -> x(y,v) - y(x,v)
def hat(v): return (v[0]*wedge(e[0], e[1]) + v[1]*wedge(e[0], e[2]) + v[2]*wedge(e[1], e[2])).applyfunc(sp.expand)      # the rotation about v
v = sp.Matrix(sp.symbols('v1:4')); H = hat(v)
assert (H*v).applyfunc(sp.expand).is_zero_matrix and (H*H - v*v.T*g + (v.T*g*v)[0]*sp.eye(3)).applyfunc(sp.expand).is_zero_matrix
def K(w):                                                # the only new kind of field: conformal inversion in u, plus two terms in Q
    s = (w.T*g*U)[0]; M = wedge(U, w) + hat(Q*w); return field(s*U - (U.T*g*U)[0]*w/2 - 2*Q*Q*w, s*q + M*q + q*M.T)
names = ['P1', 'P2', 'P3', 'R12', 'R13', 'R23', 'S', 'K1', 'K2', 'K3']
F = [field(x, sp.zeros(3)) for x in e] + [field(M*U, M*q + q*M.T) for M in (wedge(e[0], e[1]), wedge(e[0], e[2]), wedge(e[1], e[2]))] + [field(U, q)] + [K(x) for x in e]
for n, f in zip(names, F): print(n, '=', ' + '.join('(%s) d_%s' % (sp.factor(x), y) for x, y in zip(f, X) if x != 0))
G = [[sp.Poly(x, *X) for x in f] for f in F]
def br(A, B): return [sum((A[k]*B[m].diff(X[k]) - B[k]*A[m].diff(X[k]) for k in range(7)), sp.Poly(0, *X)) for m in range(7)]
def vec(f): return {(m, mon): co for m, x in enumerate(f) for mon, co in x.terms() if co != 0}
V = [vec(f) for f in G]; keys = sorted({k for w in V for k in w}); A = sp.Matrix([[w.get(k, 0) for w in V] for k in keys])
rows = list(A.T.rref()[1]); assert len(rows) == 10; Ai = A.extract(rows, range(10)).inv(); C = {}
for i, j in itertools.combinations(range(10), 2):
    w = vec(br(G[i], G[j])); assert set(w) <= set(keys); y = sp.Matrix([w.get(k, 0) for k in keys]); s = Ai*y.extract(rows, [0])
    assert A*s == y, (names[i], names[j]); C[i, j] = s; C[j, i] = -s
print('all 45 brackets stay in the span of the ten fields; the largest degree of a coefficient is', max(x.total_degree() for f in G for x in f))
ad = [sp.Matrix.hstack(*[C[i, j] if i != j else sp.zeros(10, 1) for j in range(10)]) for i in range(10)]
print('determinant of the Killing form:', sp.Matrix(10, 10, lambda i, j: (ad[i]*ad[j]).trace()).det(), '(not 0, so semisimple; of dimension 10: sp(4))')
pt = dict(zip(X, (0, 0, 0, 1, 1, 2, 3))); E = sp.Matrix([[x.subs(pt) for x in f] for f in F]).T
iso = E.nullspace(); print('at (0,0,0,1,1,2,3): det Q =', Q.det().subs(pt), '; the ten values have rank', E.rank(), '(7: transitive); the isotropy algebra has dimension', len(iso))
J = [sum((z[i]*sp.Matrix(7, 7, lambda m, k: G[i][m].diff(X[k])(*pt.values())) for i in range(10)), sp.zeros(7)) for z in iso]          # its linear parts
T = sp.Matrix(3, 3, lambda i, j: (J[i]*J[j]).trace()).det()
M = sp.Matrix.vstack(*[sp.kronecker_product(sp.eye(7), N.T) - sp.kronecker_product(N, sp.eye(7)) for N in J])                    # Y N - N Y = 0, Y written row by row
print('trace form of the isotropy algebra on the tangent space:', T, '(not 0: sl(2)); matrices commuting with it: dimension', 49 - M.to_DM().rank(), '(1: irreducible, so the isotropy algebra is maximal)')
