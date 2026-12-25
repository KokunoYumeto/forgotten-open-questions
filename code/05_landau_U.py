"""Landau's constant U (Handbuch 1909, section 65): two bounds, and a check of each that does not trust the optimizer.
U = inf (a_0 + a_1 + ... + a_n)/(a_1 - a_0) over all n and all g = sum a_k cos(k phi) >= 0 with 0 < a_0 < a_1 and a_2, ..., a_n >= 0.

    python 05_landau_U.py            both bounds, checked                  (about 10 seconds; numpy, scipy)
    python 05_landau_U.py steps      U_n, the minimum over degree <= n, for n = 2, ..., 40

UPPER BOUND. Any admissible g gives one. The optimizer proposes coefficients, we round them to multiples of 10^-12 and add a small amount d
to a_0, so that g >= 0 for certain: on a step of length h, g >= (smaller end value) - h^2/8 * sum k^2 a_k.
LOWER BOUND, for all degrees at once. Take an even measure mu >= 0 on the circle with moments m_k = integral of cos(k phi) dmu. If m_k <= 1
for k >= 2, then 0 <= integral g dmu = sum a_k m_k <= a_0 m_0 + a_1 m_1 + (a_2 + a_3 + ...), and if also m_0 + m_1 <= 2, then
a_0 + a_1 + ... + a_n >= (1 - m_1)(a_1 - a_0), so U >= 1 - m_1. (The method is that of van der Waerden, 1949; Toeplitz began it in 1909.)
We take a density that is linear between N equidistant nodes, with masses w_j at the nodes: m_k = (sin x/x)^2 * sum_j w_j cos(2 pi j k/N), x = pi k/N.
The sum has period N in k and the factor in front only falls when k grows by N, and it is 0 for k = N, 2N, ...: so the finitely many conditions with
k < N give all of them.
Written by Claude Opus 5.6 (Anthropic) at effort high, 24 December 2026. CC0."""
import sys
import numpy as np
from scipy.optimize import linprog


def upper(n, M=None):
    M = M or 20*n + 400
    t = np.linspace(0, np.pi, M + 1); C = np.cos(np.outer(t, np.arange(n + 1)))
    r = linprog(np.ones(n + 1), -C, 0*t, [[-1, 1] + [0]*(n - 1)], [1])
    return r.fun, r.x


def lower(N):
    k = np.arange(N); s = np.sinc(k/N)**2
    m = s[:, None]*np.cos(2*np.pi/N*np.outer(k, np.arange(N//2 + 1)))
    r = linprog(m[1], np.vstack([m[0] + m[1], m[2:]]), [2] + [1]*(N - 2))
    return 1 - r.fun, r.x


def check_upper(a, M=1000000, eps=1e-10):
    """a: coefficients; eps is far above the rounding errors of the sums (at most about n * 1e-16 * sum a_k)."""
    a = np.round(np.maximum(a, 0), 12); k = np.arange(len(a)); h = np.pi/M; low = np.inf
    for s in range(0, M + 1, 20000):
        t = h*np.arange(s, min(s + 20001, M + 1)); low = min(low, (np.cos(np.outer(t, k)) @ a).min())
    d = max(0, -(low - h*h/8*(k*k*a).sum() - eps)); a[0] += d
    return a.sum()/(a[1] - a[0]) + eps, d


def check_lower(w, N, eps=1e-10):
    w = np.round(np.maximum(w, 0), 12); k = np.arange(N)
    m = np.sinc(k/N)**2*(np.cos(2*np.pi/N*np.outer(k, np.arange(N//2 + 1))) @ w)
    c = max(1, m[2:].max() + eps, (m[0] + m[1])/2 + eps)         # divide the measure by c, and every condition holds
    return 1 - m[1]/c - eps, c - 1


if __name__ == '__main__':
    if sys.argv[1:] == ['steps']:
        for n in range(2, 41): print(n, '%.7f' % upper(n, 400*n)[0])
        sys.exit()
    n, N = 200, 960
    u, a = upper(n); U, d = check_upper(a); print('degree %d: optimizer %.8f, checked U < %.8f   (added to a_0: %.1e)' % (n, u, U, d))
    l, w = lower(N); L, c = check_lower(w, N); print('nodes %d: optimizer %.8f, checked U > %.8f   (measure divided by 1 + %.1e)' % (N, l, L, c))
    print('lower(60) = %.5f, already above 5.8726' % lower(60)[0])
