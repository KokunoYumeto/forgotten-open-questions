r"""Heat flows u_t = Lap u in space with fixed isothermal curves:  u = F(t, alpha, beta).

For a polynomial v the flow with u = v at t = 0 is  u = v + t Lap v + t^2/2 Lap^2 v + ...  (a finite sum).  It depends on t and on two
functions only exactly if the gradients of v, Lap v, Lap^2 v, ... span at most a plane at every point: all 3 x 3 determinants vanish.

python 06_isothermal_curves.py             the test stays(v), and checks of the examples on the page (sympy)
python 06_isothermal_curves.py quintics    random search among the homogeneous quintics (half a minute); every solution found is of a kind on the page
python 06_isothermal_curves.py picture     06_curves.png

All homogeneous quintics v with Lap^2 v not 0.  Turn and scale so that Lap^2 v = 120 z.  Then v = z^5 + h5 + R^2 h3 (R^2 = x^2+y^2+z^2; h5, h3 harmonic)
and Lap v = 20 z^3 + 18 h3, and the condition says: for fixed z, w = h5 + R^2 h3 and h3 are dependent polynomials in x, y.  Dependent polynomials are
polynomials in one g(x, y) (coefficients: functions of z).  If g has degree 1 in x, y, or if h3 is not constant and g = x^2+y^2, the curves are parallel lines or circles.
h3 = 0: v = z^5 + h5.   h3 of degree 1 in x, y is never harmonic and homogeneous of degree 3 unless h3 = 0.
Degree 2: h3 = z(q + c z^2) with Lap q = -6c; w = A z^5 + B z^3 q + C z q^2; Lap w = 18 h3 forces C = 0 (unless |grad q|^2 is a multiple of q: circles, lines), B = 3: v = c' z^5 + 3 z^3 q.
Degree 3: g = h3, w = a z^2 h3 + b z^5; Lap w = 18 h3 gives 4a z dh3/dz = (18 - 2a) h3 - 20 b z^3, so a = 9 and h3 = k(x, y): v = z^5 + 9 z^2 k.

Claude Opus 5.6 (Anthropic), 24 December 2026. CC0."""
import sys
from itertools import combinations
from sympy import symbols, diff, expand, simplify, Matrix, sqrt, re, I, exp, sin, cos

X = x, y, z = symbols('x y z', real=True); t = symbols('t', positive=True)
def lap(f): return expand(sum(diff(f, s, 2) for s in X))
def stays(v):
    L = [expand(v)]
    while lap(L[-1]) != 0: L.append(lap(L[-1]))
    G = [[diff(f, s) for s in X] for f in L]
    return all(expand(Matrix(T).det()) == 0 for T in combinations(G, 3))

def checks():
    print('z^5 + z^3 (x^2 + 4 y^2):', stays(z**5 + z**3*(x**2 + 4*y**2)), ' z^5 + z^2 (x^3 - 3 x y^2):', stays(z**5 + z**2*(x**3 - 3*x*y**2)),
          ' z^5 + a harmonic quintic:', stays(z**5 + x**5 - 10*x**3*y**2 + 5*x*y**4), ' z^5 + x^3 y^2:', stays(z**5 + x**3*y**2))
    R = sqrt(x**2 + y**2 + z**2); a = 2*x*y/(R + z)**2
    print('Zaremba I: alpha = Im((x+iy)/(R+z))^2 is harmonic:', simplify(sum(diff(a, s, 2) for s in X)) == 0, ' and constant on rays:', simplify(sum(s*diff(a, s) for s in X)) == 0)
    g = exp(-R**2/(4*t))/t**sympy.Rational(3, 2); u = a*g
    print('           u = alpha t^(-3/2) exp(-R^2/4t) is a heat flow:', simplify((diff(u, t) - sum(diff(u, s, 2) for s in X))/g) == 0)
    w = z + (x + I*y)**2; f = lambda w: w**4 + 12*t*w**2 + 12*t**2                     # f_t = f_ww
    u = expand(re(expand(f(w)))); print('Re f(z + (x+iy)^2, t) is a heat flow:', expand(diff(u, t) - lap(u)) == 0, ' its curves stay:', stays(u.subs(t, 0)))
    a, b, c, d = symbols('a b c d', real=True); A, B = cos(a*x)*cos(b*y)*exp(c*z), sin(a*x)*sin(b*y)*exp(d*z)
    print('three exponentials: grad A . grad B =', simplify(sum(diff(A, s)*diff(B, s) for s in X)/(A*B)), '* A B')

def quintics(runs=1500):
    import numpy as np; from sympy import Poly, solve, lambdify; from scipy.optimize import least_squares; from collections import Counter
    def harmonic(n):
        M = [x**i*y**j*z**(n - i - j) for i in range(n + 1) for j in range(n + 1 - i)]; c = symbols('c0:%d' % len(M)); f = sum(p*q for p, q in zip(c, M))
        g = expand(f.subs(solve(Poly(lap(f), *X).coeffs(), c, dict=True)[0])); F = sorted(g.free_symbols - set(X), key=str)
        return [expand(g.subs({p: int(p == q) for p in F})) for q in F]
    a, b = symbols('a0:7'), symbols('b0:11'); h3 = sum(p*q for p, q in zip(a, harmonic(3))); h5 = sum(p*q for p, q in zip(b, harmonic(5)))
    v = expand(z**5 + h5 + (x**2 + y**2 + z**2)*h3); w = lap(v); eq = Poly(expand(diff(v, x)*diff(w, y) - diff(v, y)*diff(w, x)), *X).coeffs()
    f = lambdify([a + b], eq, 'numpy'); D = lambdify([a + b], Matrix(eq).jacobian(a + b), 'numpy'); rng = np.random.default_rng(1); C = Counter()
    F = lambda s: np.append(np.array(f(s), float), 10*(s[:7]@s[:7] - 1)); dF = lambda s: np.vstack([np.array(D(s), float), np.append(20*s[:7], np.zeros(11))])
    GR = [lambdify([a + b, X], [diff(h, q) for q in X], 'numpy') for h in (h3, v)]
    def kind(s):
        P = rng.normal(size=(40, 3)); G = [np.array([h(s, p) for p in P], float) for h in GR]
        S = np.linalg.svd(np.vstack(G))[1]
        if S[-1] < 1e-4*S[0]: return 'parallel lines'
        if max(np.abs(P[:, 0]*g[:, 1] - P[:, 1]*g[:, 0]).max() for g in G) < 1e-3: return 'circles'
        q = Poly(h3.subs(dict(zip(a, s[:7]))), z); d = sorted(m[0] for m, c in q.terms() if max(abs(float(k)) for k in Poly(c, x, y).coeffs()) > 1e-4)
        return {(1, 3): 'z^5 + z^3 q(x, y)', (1,): 'z^5 + z^3 q(x, y)', (0,): 'z^5 + z^2 k(x, y)'}.get(tuple(d), 'something else: z-degrees %s' % d)
    for _ in range(runs):
        s = rng.normal(size=18)*rng.choice([.3, 1, 3]); s[:7] /= np.linalg.norm(s[:7]); r = least_squares(F, s, jac=dF, xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=400)
        C[kind(r.x) if np.abs(r.fun).max() < 1e-9 else 'no convergence'] += 1
    print('h3 not 0,', len(eq), 'equations,', runs, 'starts:', dict(C))

def picture():
    import subprocess, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; from matplotlib import font_manager as fm; from matplotlib.collections import LineCollection
    fm.fontManager.addfont(subprocess.run(['kpsewhich', 'EBGaramond-Regular.otf'], capture_output=True, text=True).stdout.strip()); plt.rcParams['font.family'] = 'EB Garamond'
    az, el = np.radians(-62), np.radians(22); e = np.array([-np.sin(az), np.cos(az), 0]); n = np.array([np.cos(el)*np.cos(az), np.cos(el)*np.sin(az), np.sin(el)]); up = np.cross(n, e)
    INK, GR = np.array([120, 32, 22])/255, np.array([.62, .62, .62])
    def draw(ax, curves, thin=()):
        for P, col, lw in [(c, GR, .5) for c in thin] + [(c, INK, 1.25) for c in curves]:
            P = np.asarray(P, float); q = np.c_[P@e, P@up]; d = P@n; s = np.stack([q[:-1], q[1:]], 1); m = (d[:-1] + d[1:])/2; a = np.clip(.62 + .42*m, .22, 1)
            ax.add_collection(LineCollection(s, colors=np.c_[np.tile(col, (len(m), 1)), a], linewidths=lw, capstyle='round', zorder=2 + (col is INK)))
        ax.set_aspect('equal'); ax.autoscale(); ax.axis('off')
    p = np.linspace(0, 2*np.pi, 400); one = 0*p; fig, A = plt.subplots(1, 4, figsize=(7.05, 1.75), gridspec_kw={'wspace': .12}); C, S = np.cos, np.sin
    draw(A[0], [np.c_[C(p), S(p), .32*p + c] for c in np.arange(0, 2, .335)*1.0][:6], [np.c_[C(p), S(p), one + h] for h in (0, 3.68)])          # helices: r, z - .32 phi constant
    T = np.linspace(-1, 1, 300); curves = []                                                                                                     # Zaremba I on a half sphere: 2 xi eta constant, xi + i eta = (x+iy)/(R+z)
    for c in (.12, .36, .7):
        lo = np.sqrt((1 - np.sqrt(1 - c*c))/2); xi = np.exp(np.linspace(np.log(lo), np.log(c/2/lo), 300)); et = c/2/xi
        for a, b in ((xi, et), (-xi, -et), (-xi, et), (xi, -et)): r = a*a + b*b; curves.append(np.c_[2*a, 2*b, 1 - r]/(1 + r)[:, None])
    draw(A[1], curves, [np.c_[C(p), S(p), one]] + [np.c_[C(p/2)*C(f), C(p/2)*S(f), S(p/2)] for f in (np.pi/4, 3*np.pi/4)])
    curves = []                                                                                                                                  # Zaremba II: x^2+y^2 = 1 cut by y^2+z^2 = b^2
    for b in (.45, .8, 1.25, 1.6):
        if b < 1: q = b*S(p); curves += [np.c_[k*np.sqrt(1 - q*q), q, b*C(p)] for k in (1, -1)]
        else: curves += [np.c_[C(p), S(p), k*np.sqrt(b*b - S(p)**2)] for k in (1, -1)]
    draw(A[2], curves, [np.c_[C(p), S(p), one + h] for h in (-1.75, 1.75)])
    curves, thin = [], []                                                                                                                        # w = z + zeta^2 constant: 2xy = c and z + x^2 - y^2 constant
    c = .5; xi = np.exp(np.linspace(np.log(.2), np.log(c/2/.2), 300)); et = c/2/xi
    for k in (1, -1):
        curves += [np.c_[k*xi, k*et, h - .55*(xi*xi - et*et)] for h in (-.9, -.45, 0, .45, .9)]
        thin += [np.c_[k*xi, k*et, 0*xi + h] for h in (-1.75, 1.75)] + [np.c_[one[:9] + k*xi[m], one[:9] + k*et[m], np.linspace(-1.75, 1.75, 9)] for m in (0, -1)]
    draw(A[3], curves, thin)
    for a, s in zip(A, ('Weber: helices', 'Zaremba: α constant, on spheres', 'Zaremba: two cylinders', 'w = z + (x + iy)² constant')):
        q = a.get_position(); fig.text((q.x0 + q.x1)/2, .02, s, fontsize=9, ha='center', va='top')
    fig.savefig('06_curves.png', dpi=500, bbox_inches='tight', pad_inches=.02)

import sympy
if __name__ == '__main__': {'': checks, 'quintics': quintics, 'picture': picture}[''.join(sys.argv[1:])]()
