"""04_cyclotomic.py: test Kummer's assumption (B) on cyclotomic units modulo p
in Z[zeta_p]/(p) = F_p[pi]/(pi^(p-1)) (zeta_p = 1 - pi) for all odd primes 5 <= p <= 103.
Single-threaded pure Python (stdlib only)."""
import sys
from fractions import Fraction

sys.stdout.reconfigure(encoding='utf-8', errors='replace')


def bernoulli_irregular_indices(p):
    B = [Fraction(0)] * p
    B[0] = Fraction(1)
    for m in range(1, p - 1):
        if m > 1 and m % 2 == 1:
            continue
        s, comb = Fraction(0), 1
        for k in range(m):
            s += comb * B[k]
            comb = comb * (m + 1 - k) // (k + 1)
        B[m] = -s / (m + 1)
    return [k for k in range(2, p - 1, 2) if B[k].numerator % p == 0]


def pmul(a, b, p, deg):
    res = [0] * deg
    for i, x in enumerate(a):
        if x:
            for j in range(min(len(b), deg - i)):
                res[i + j] = (res[i + j] + x * b[j]) % p
    return res


def ppow(a, e, p, deg):
    res = [0] * deg
    res[0] = 1
    base = a[:]
    while e > 0:
        if e & 1:
            res = pmul(res, base, p, deg)
        base = pmul(base, base, p, deg)
        e >>= 1
    return res


def pinv(a, p, deg):
    inv0 = pow(a[0], -1, p)
    res = [0] * deg
    res[0] = inv0
    for k in range(1, deg):
        s = sum(a[i] * res[k - i] for i in range(1, k + 1)) % p
        res[k] = (-s * inv0) % p
    return res


def least_prim_root(p):
    for g in range(2, p):
        if len({pow(g, k, p) for k in range(1, p)}) == p - 1:
            return g


def cyclotomic_mod_p(p):
    """Return list of (i, c) where the omega^i-component E_i of the fundamental
    cyclotomic unit eta = zeta^((1-g)/2) (1 - zeta^g)/(1 - zeta) satisfies E_i == c (mod p)."""
    deg = p - 1
    g = least_prim_root(p)
    inv2 = (p + 1) // 2
    z_full = [0] * p
    z_full[0], z_full[1] = 1, p - 1
    z_poly = z_full[:deg]

    def ratio(a):
        za = ppow(z_full, a, p, p)
        return [(-za[k + 1]) % p for k in range(deg)]

    def sigma_eta(a):
        ez = (a * (1 - g) * inv2) % p
        return pmul(ppow(z_poly, ez, p, deg), pmul(ratio((a * g) % p), pinv(ratio(a % p), p, deg), p, deg), p, deg)

    etas = [sigma_eta(pow(g, k, p)) for k in range((p - 1) // 2)]
    hits = []
    for i in range(2, p - 1, 2):
        E = [0] * deg
        E[0] = 1
        for k, eta_k in enumerate(etas):
            rk = pow(g, (p - 1 - i) * k, p)
            E = pmul(E, ppow(eta_k, rk, p, deg), p, deg)
        if all(c == 0 for c in E[1:]):
            hits.append((i, E[0]))
    return g, hits


if __name__ == '__main__':
    primes = [p for p in range(5, 104) if all(p % d for d in range(2, int(p**0.5) + 1))]
    regular = []
    for p in primes:
        irreg = bernoulli_irregular_indices(p)
        g, hits = cyclotomic_mod_p(p)
        assert [i for i, _ in hits] == irreg
        if not irreg:
            regular.append(p)
        else:
            print(f"Irregular p={p:3d} (g={g}): p | B_i for i={irreg}; E_i == c (mod p): {hits}")
    print(f"All {len(regular)} regular primes in [5, 103] had zero E_i == const (mod p): {regular}")
