r"""Maxwell's number n (Treatise on Electricity and Magnetism I, 1873, art. 308-309) for every ratio s = rho'/rho of the two resistivities.

Radius a = 1.  J(r) = current density through the mouth, total current 1.  By Dirichlet's and Thomson's principles
    n(s) = pi * min { C(J)/s + H(J) :  2 pi int_0^1 J r dr = 1 },
H(J) = energy of the flow in the half-space z > 0,  C(J) = excess energy of the flow in the cylinder z < 0 (zero for uniform J).
With j(k) = int_0^1 J(r) J_0(kr) r dr  and  i(k) = int_0^1 J(r) I_0(kr) r dr :
    H(J) = 2 pi int_0^oo j(k)^2 dk,        C(J) = H(J) + 4 * f.p. int_0^oo K_1(k)/I_1(k) * i(k)^2 dk      (f.p.: finite part at k = 0).
Trial currents (1-r^2)^mu; j and i are then Bessel functions, H is a Weber-Schafheitlin integral in closed form.
At the rim J ~ (1-r)^(nu-1) with nu = (2/pi) arctan sqrt(1 + 2/s); the exponents mu follow from this, and the convergence is fast.

python 07_end_correction.py            table of n(s), about four minutes (needs mpmath)
python 07_end_correction.py digits     n(1) to 40 digits and a search for a linear relation with simple constants

Claude Opus 5.6 (Anthropic), 24 December 2026. CC0."""
import sys
from mpmath import mp, mpf, matrix, lu_solve, gamma, besseli, besselk, pi, sqrt, atan, power, nstr
from mpmath.calculus.quadrature import GaussLegendre

DIGITS = 42 if sys.argv[1:] == ['digits'] else 22
mp.dps = 3*DIGITS + 30
TERMS, K0 = 60, mpf(70)                      # beyond K0 the integrand is integrated from its asymptotic series

def series_I(a):                             # sqrt(2 pi k) e^-k I_a(k) = sum c_j k^-j ; for sqrt(2k/pi) e^k K_a(k) the signs do not alternate
    c = [mpf(1)]
    for j in range(1, TERMS): c.append(-c[-1]*(4*a*a - (2*j - 1)**2)/(8*j))
    return c
def times(a, b): return [sum(a[i]*b[n - i] for i in range(n + 1)) for n in range(TERMS)]
def inverse(a):
    b = [1/a[0]]
    for n in range(1, TERMS): b.append(-sum(a[i]*b[n - i] for i in range(1, n + 1))/a[0])
    return b
S1 = series_I(mpf(1)); RATIO = times([c*(-1)**j for j, c in enumerate(S1)], inverse(S1))      # K_1/I_1 = pi e^-2k * this

def nodes01():                               # double exponential rule on [0, 1]
    h = mpf(1)/64; out = []
    for k in range(-340, 341):
        u = pi/2*mp.sinh(k*h); d = mp.exp(-abs(u))/mp.cosh(u); x = d/2 if k < 0 else 1 - d/2
        w = h*pi/4*mp.cosh(k*h)/mp.cosh(u)**2
        if x > mpf(10)**(-DIGITS - 2) and w > mpf(10)**(-2*DIGITS): out.append((x, w))
    return out
GL = GaussLegendre(mp).calc_nodes(5, mp.prec); P = [1, 2, 4, 7, 12, 20, 32, 48, 70]
N1 = nodes01(); N2 = [(mpf(a + b)/2 + mpf(b - a)/2*x, mpf(b - a)/2*w) for a, b in zip(P, P[1:]) for x, w in GL]
Q1 = [besselk(1, k)/besseli(1, k) for k, w in N1]; Q2 = [besselk(1, k)/besseli(1, k) for k, w in N2]

class Trial:                                 # J = (mu+1)/pi (1-r^2)^mu
    def __init__(self, mu):
        self.a = a = mpf(mu) + 1; self.c = c = power(2, a - 1)*gamma(a)*a/pi
        self.v1 = [c*besseli(a, k)/power(k, a) for k, w in N1]; self.v2 = [c*besseli(a, k)/power(k, a) for k, w in N2]; self.s = series_I(a)
def H(f, g):
    a, b, q = f.a, g.a, mpf(1)/2
    return 2*pi*f.c*g.c*gamma(a + b)*gamma(q)/(power(2, a + b)*gamma(a + q)*gamma(b + q)*gamma(a + b + q))
def C(f, g):
    A = 1/(2*pi*pi)
    s = sum(w*(q*x*y - A/(k*k)) for (k, w), q, x, y in zip(N1, Q1, f.v1, g.v1)) - A + sum(w*q*x*y for (k, w), q, x, y in zip(N2, Q2, f.v2, g.v2))
    p = f.a + g.a + 1; t = sum(c*power(K0, 1 - p - j)/(p + j - 1) for j, c in enumerate(times(times(f.s, g.s), RATIO)))
    return H(f, g) + 4*(s + f.c*g.c*t/2)
def exponents(s, m):
    nu = 2/pi*atan(sqrt(1 + 2/mpf(s)))
    return [0] + [nu - 1 + k for k in range(m)] + [1 - nu + k for k in range(m)] + list(range(1, m))
def solve(s, m):
    B = [Trial(x) for x in exponents(s, m)]; n = len(B); M = matrix(n, n)
    for i in range(n):
        for j in range(i + 1): M[i, j] = M[j, i] = C(B[i], B[j])/mpf(s) + H(B[i], B[j])
    x = lu_solve(M, matrix([1]*n)); return pi/sum(x), [y/sum(x) for y in x]

if __name__ == '__main__':
    u, e = Trial(0), Trial(-mpf(1)/2); kappa = 8/(3*pi) - pi/4; b = pi*C(e, e)
    print('checks: C(uniform) =', nstr(C(u, u), 3), ' pi H(uniform) - 8/(3 pi) =', nstr(pi*H(u, u) - 8/(3*pi), 3), ' pi H(disc) - pi/4 =', nstr(pi*H(e, e) - pi/4, 3))
    print('kappa =', nstr(kappa, 15), ' b =', nstr(b, 15), ' kappa/b =', nstr(kappa/b, 10))
    if DIGITS == 42:
        for m in (8, 12): x = solve(1, m)[0]; print(3*m, 'trial currents: n(1) =', nstr(x, 40), flush=True)
        mp.dps = 38; one = mpf(1); L = {'1': one, 'pi': pi, '1/pi': 1/pi, 'sqrt3': sqrt(3), 'sqrt3/pi': sqrt(3)/pi, 'log2/pi': mp.log(2)/pi, 'log3/pi': mp.log(3)/pi}
        print('integer relation of n(1) with', ', '.join(L), ', coefficients up to 1000:', mp.pslq([x] + list(L.values()), maxcoeff=10**3, maxsteps=10**6)); sys.exit()
    print('   s     lower bound     n(s), 15 and 24 trial currents              upper bound')
    for s in ('0.01', '0.1', '0.25', '0.5', '1', '2', '4', '10', '100'):
        t = mpf(s); print('%5s' % s, nstr(pi/4 + kappa/(1 + t), 9), nstr(solve(s, 5)[0], 20), nstr(solve(s, 8)[0], 20), nstr(pi/4 + kappa/(1 + kappa/b*t), 9), flush=True)
