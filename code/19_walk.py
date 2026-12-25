"""Question 19. How far from home must a closed walk go, if its steps may be put into another order?
python 19_walk.py            the example of the page: m+m small steps and two unit steps
python 19_walk.py picture    the drawing (TikZ); the search for worse walks is 19_climb.py"""
import sys, random
from math import sqrt, hypot, cos, sin, pi
from functools import cache

def home(steps, copies):
    "least possible value, over all orders, of the greatest distance from the start; steps[j] is taken copies[j] times"
    @cache
    def best(n):
        if not any(n): return 0.0
        here = hypot(*(sum(k * v[i] for k, v in zip(n, steps)) for i in range(len(steps[0]))))
        return max(here, min(best(n[:j] + (n[j] - 1,) + n[j + 1:]) for j in range(len(n)) if n[j]))
    return best(tuple(copies))

def example(m):
    t = 1 / (2 * m); a = sqrt(1 - 2 * t * t)
    return [(a, -t, -t), (-a, -t, -t), (0, 1, 0), (0, 0, 1)], (m, m, 1, 1)

def picture():
    r = random.Random(1913); n = 15
    while 1:
        w = [r.uniform(0, 2 * pi) for _ in range(n - 1)]; S = [(cos(x) * l, sin(x) * l) for x in w for l in [r.uniform(.6, 1)]]; e = (-sum(x for x, y in S), -sum(y for x, y in S))
        if .6 < hypot(*e) <= 1 and 2.1 < max(hypot(sum(x for x, y in S[:k]), sum(y for x, y in S[:k])) for k in range(1, n)) < 2.4: break
    S.append(e); N = 1 << n; P = [(0., 0.)] * N; B = [0.] * N; C = [0] * N
    for a in range(1, N):
        i = (a & -a).bit_length() - 1; q = P[a & (a - 1)]; P[a] = (q[0] + S[i][0], q[1] + S[i][1])
        b, C[a] = min((B[a ^ (1 << j)], j) for j in range(n) if a >> j & 1); B[a] = max(b, hypot(*P[a]))
    o, a = [], N - 1
    while a: o.append(C[a]); a ^= 1 << C[a]
    for name, order, dx in (('as they came', range(n), 0), ('in the best order', o[::-1], 2.9)):
        x = y = far = 0; Q = [(0, 0)]
        for i in order: x += S[i][0]; y += S[i][1]; Q.append((x, y)); far = max(far, hypot(x, y))
        print('%% %s: greatest distance %.4f' % (name, far)); print('\\draw[ink,line width=.6pt,line join=round] ' + '--'.join('(%.3f,%.3f)' % (u + dx, v) for u, v in Q[:-1]) + '--cycle;')
        for u, v in Q[1:-1]: print('\\fill[ink] (%.3f,%.3f) circle(1pt);' % (u + dx, v))

if __name__ == '__main__':
    if 'picture' in sys.argv: picture()
    else:
        for m in (1, 3, 5, 9, 15): print(m, '%.5f' % home(*example(m)), 'sqrt(3/2 - 1/(2m^2)) = %.5f' % sqrt(1.5 - .5 / m**2))
        print('the limit sqrt(6)/2 = %.5f;' % (sqrt(6) / 2), 'the four corners of a regular tetrahedron: %.5f' % home([(1 / 3**.5 * a, 1 / 3**.5 * b, 1 / 3**.5 * c) for a, b, c in ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))], (1, 1, 1, 1)))
