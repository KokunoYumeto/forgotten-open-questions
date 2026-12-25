import numpy as np, json, time
from math import isqrt
def odd(D):
    r = isqrt(D); P, Q, B0, B1 = 1, 2, 0, 1; a = (1 + r) // 2
    while True:
        P = a * Q - P; Q = (D - P * P) // Q
        if Q == 2: return B1 & 1
        a = (P + r) // Q; B0, B1 = B1, (a * B1 + B0) & 1
G = [37, 101, 141, 189, 197, 269, 325, 333, 349, 373, 381, 389, 405, 485, 557, 573]
L = list(range(5, 600, 8)); no = [D for D in L if not odd(D)]
print('numbers 8n+5 below 600:', len(L), '; without an odd solution:', len(no), '; the same as Gauss:', no == G)
# direct check by trying q = 1, 2, 3, ... in p^2 - D q^2 = 4
def first(D):
    q = 1
    while True:
        s = D * q * q + 4; p = isqrt(s)
        if p * p == s: return p, q
        q += 1
        if q > 300000: return None
c = {D: first(D) for D in L}; bad = [D for D in L if c[D] and (c[D][1] % 2 == 1) != bool(odd(D))]; print('direct search agrees for', sum(1 for D in L if c[D]) - len(bad), 'of', sum(1 for D in L if c[D]), 'found; differs:', bad); print('examples:', {D: c[D] for D in (5, 13, 21, 29, 37, 45, 53, 61, 101)})
try:
    from numba import njit
    @njit(cache=False)
    def run(N):
        sf = np.ones(N + 1, np.uint8); k = 3
        while k * k <= N:
            sf[k * k::k * k] = 0; k += 2
        o = np.zeros(N // 8 + 1, np.uint8); s = np.zeros(N // 8 + 1, np.uint8); i = 0
        for D in range(5, N, 8):
            r = int(np.sqrt(float(D)))
            while r * r > D: r -= 1
            while (r + 1) * (r + 1) <= D: r += 1
            P, Q, B0, B1, a = 1, 2, 0, 1, (1 + r) // 2
            while True:
                P = a * Q - P; Q = (D - P * P) // Q
                if Q == 2: break
                a = (P + r) // Q; B0, B1 = B1, (a * B1 + B0) & 1
            o[i] = B1; s[i] = sf[D]; i += 1
        return o[:i], s[:i]
    t = time.time(); run(1000); o, s = run(4000000); D = np.arange(5, 4000000, 8); print('time', round(time.time() - t, 1))
    out = []
    for X in (600, 1000, 3000, 10**4, 3 * 10**4, 10**5, 3 * 10**5, 10**6, 4 * 10**6):
        m = D < X; q = m & (s == 1); out.append((X, int(m.sum()), int((m & (o == 0)).sum()), int(q.sum()), int((q & (o == 0)).sum()))); x = out[-1]; print(x, 'all: %.4f' % (x[2] / x[1]), 'squarefree: %.4f' % (x[4] / x[3]), 'Breuer-Punch: %.4f' % (1 / 3 - .024 * np.pi**2 * X**(-1 / 6)))
    json.dump(out, open('counts.json', 'w')); xs = np.unique(np.logspace(np.log10(300), np.log10(4e6), 160).astype(int)); np.savetxt('curve.dat', [[x, ((D < x) & (s == 1) & (o == 0)).sum() / max(1, ((D < x) & (s == 1)).sum())] for x in xs], fmt='%.6g')
except ImportError: print('no numba')
