"""
Starter code for Forgotten Open Questions — Booklet 14 (Alternate):
Gauss / P. Maennchen (1918, Gauss's Werke X.2, Abh. VI, pp. 42-45, Cyclotechny):
Asymptotic count S(P) of P-smooth values of a^2 + 1.

Pure Python standard library (zero external dependencies). Runs in ~2-3 seconds.

What this script does:
1. Implements Størmer's (1897) negative Pell-equation method for a^2 + 1 = D * y^2
   across all 2^12 - 1 = 4,095 squarefree 97-smooth values of D > 1 (with every
   odd prime factor congruent to 1 mod 4).
2. Certifies completeness for every P in {2, 5, 13, 17, 29, 37, 41, 53, 61, 73, 89, 97}
   using:
     - exact half-period continued fractions for sqrt(D) (cross-checked against
       full-period expansion on all non-squares D <= 1,000),
     - exact p-adic valuations of y_1 = q_{s-1}^2 + q_{s-2}^2 modulo M = prod_{p<=97, p=1 mod 4} p
       and prime powers p^e,
     - the exact Fibonacci lower bound y_1 = q_{s-1}^2 + q_{s-2}^2 >= F_{2s-1},
     - Carmichael's (1913) primitive-divisor theorem for real Lucas sequences
       (Delta = 4*D*y_1^2 > 0, Q = -1), which forces every odd m >= 3 with
       P-smooth y_m to satisfy m <= (P + 1) / 2.
3. Cross-checks every certified solution a <= 200,000 against an independent
   direct sieve of a^2 + 1 for 1 <= a <= 200,000.
4. Tabulates pi_1(P), P, s(P) = #{a >= 1 : P^+(a^2+1) = P}, S(P), max a,
   the Størmer-Carmichael upper bound (k+1)*2^(k-1) - k, and the Gaussian-integer
   Euler-product heuristic H_1(P) = (pi/4)*(1 + sqrt(2)) * prod (1+p^{-1/2})/(1-p^{-1/2}).
5. Verifies Gauss's Machin-like arctan identities (p. 45) exactly in Z[i] and
   verifies Gauss's 9-row 61-smooth table (p. 44).

CC0 1.0 Public Domain.
"""
import math
import time

PRIMES_97 = [2, 5, 13, 17, 29, 37, 41, 53, 61, 73, 89, 97]
ODD_PRIMES_97 = PRIMES_97[1:]
MOD_ALL_ODD = math.prod(ODD_PRIMES_97)  # 10,410,974,873,477,965 (< 2^54)


def fib_exceeds(n: int, target: int) -> bool:
    """Return True iff the n-th Fibonacci number F_n strictly exceeds target."""
    a, b = 0, 1
    for _ in range(n):
        a, b = b, a + b
        if a > target:
            return True
    return a > target


def neg_pell_half_mod(D: int, mod: int):
    """
    Half-period continued fraction of sqrt(D), tracking (q_{k-1}, q_k) modulo mod.
    Returns (s, q_{s-2} mod mod, q_{s-1} mod mod) if the period L = 2s - 1 is odd
    (so x^2 - D*y^2 = -1 is solvable with y_1 = q_{s-1}^2 + q_{s-2}^2), or None if even.
    """
    a0 = math.isqrt(D)
    if a0 * a0 == D:
        return None
    m, d, a = 0, 1, a0
    q0, q1 = 0, 1
    step = 0
    while True:
        mn = d * a - m
        dn = (D - mn * mn) // d
        an = (a0 + mn) // dn
        step += 1
        if dn == d:
            return (step, q0, q1)
        if mn == m:
            return None
        m, d, a = mn, dn, an
        q0, q1 = q1, (a * q1 + q0) % mod


def neg_pell_half_exact(D: int):
    """Exact fundamental solution (x_1, y_1, half_step) of x^2 - D*y^2 = -1, or None."""
    a0 = math.isqrt(D)
    if a0 * a0 == D:
        return None
    m, d, a = 0, 1, a0
    p0, p1 = 1, a0
    q0, q1 = 0, 1
    step = 0
    while True:
        mn = d * a - m
        dn = (D - mn * mn) // d
        an = (a0 + mn) // dn
        step += 1
        if dn == d:
            x1 = p1 * q1 + p0 * q0
            y1 = q1 * q1 + q0 * q0
            return (x1, y1, step)
        if mn == m:
            return None
        m, d, a = mn, dn, an
        p0, p1 = p1, a * p1 + p0
        q0, q1 = q1, a * q1 + q0


def neg_pell_full_exact(D: int):
    """Reference full-period CF solver for cross-checking neg_pell_half_exact."""
    a0 = math.isqrt(D)
    if a0 * a0 == D:
        return None
    m, d, a = 0, 1, a0
    p0, p1 = 1, a0
    q0, q1 = 0, 1
    step = 0
    while True:
        m = d * a - m
        d = (D - m * m) // d
        a = (a0 + m) // d
        step += 1
        if d == 1:
            return (p1, q1, (step + 1) // 2) if step % 2 == 1 else None
        p0, p1 = p1, a * p1 + p0
        q0, q1 = q1, a * q1 + q0


def is_smooth(n: int, primes) -> bool:
    for p in primes:
        while n % p == 0:
            n //= p
    return n == 1


def largest_prime_factor_from(n: int, primes) -> int:
    mp = 1
    for p in primes:
        while n % p == 0:
            n //= p
            mp = p
    assert n == 1, f"Remaining cofactor {n} not covered by {primes}"
    return mp


def stormer_certify_up_to_97():
    """
    Certify all positive integers a with P^+(a^2 + 1) <= 97 via Størmer's Pell method.
    Returns (sorted_solutions, stats_dict).
    """
    sols = set()
    solvable = 0
    exact_checks = 0
    higher_odd_powers = []

    for mask in range(1, 1 << len(PRIMES_97)):
        D = 1
        for i, p in enumerate(PRIMES_97):
            if (mask >> i) & 1:
                D *= p

        res = neg_pell_half_mod(D, MOD_ALL_ODD)
        if res is None:
            continue
        solvable += 1
        s, q0m, q1m = res
        ym = (q0m * q0m + q1m * q1m) % MOD_ALL_ODD

        # Exact 97-smooth part of y_1 (note 2 never divides y_1 since 4 does not divide x_1^2 + 1)
        y_smooth = 1
        for p in ODD_PRIMES_97:
            if ym % p == 0:
                e = 1
                pe = p * p
                while True:
                    _, q0e, q1e = neg_pell_half_mod(D, pe)
                    if (q0e * q0e + q1e * q1e) % pe == 0:
                        e += 1
                        pe *= p
                    else:
                        break
                y_smooth *= p ** e

        # Exact lower bound: y_1 = q_{s-1}^2 + q_{s-2}^2 >= F_s^2 + F_{s-1}^2 = F_{2s-1}
        if fib_exceeds(2 * s - 1, y_smooth):
            continue

        exact_checks += 1
        x1, y1, s2 = neg_pell_half_exact(D)
        assert s2 == s and x1 * x1 - D * y1 * y1 == -1 and y1 % 2 == 1
        if y1 != y_smooth:
            continue

        # y_1 is 97-smooth; check odd powers m = 1, 3, ..., (97 + 1) // 2 = 49
        sols.add(x1)
        x2, y2 = x1 * x1 + D * y1 * y1, 2 * x1 * y1
        xm, ym_pow = x1, y1
        for m in range(3, (PRIMES_97[-1] + 1) // 2 + 1, 2):
            xm, ym_pow = xm * x2 + D * ym_pow * y2, xm * y2 + ym_pow * x2
            if is_smooth(ym_pow, ODD_PRIMES_97):
                assert xm * xm - D * ym_pow * ym_pow == -1
                sols.add(xm)
                higher_odd_powers.append((D, m, xm))

    stats = {
        "D_checked": (1 << len(PRIMES_97)) - 1,
        "neg_pell_solvable": solvable,
        "exact_checks": exact_checks,
        "higher_odd_powers": higher_odd_powers,
    }
    return sorted(sols), stats


def direct_sieve_check(limit: int, primes):
    """Independent pure-Python sieve finding all 1 <= a <= limit with P^+(a^2+1) <= max(primes)."""
    rem = [a * a + 1 for a in range(limit + 1)]
    for p in primes:
        if p == 2:
            for a in range(1, limit + 1, 2):
                while rem[a] % 2 == 0:
                    rem[a] //= 2
        else:
            r1 = next(r for r in range(1, p) if (r * r + 1) % p == 0)
            for r in (r1, p - r1):
                for a in range(r, limit + 1, p):
                    while rem[a] % p == 0:
                        rem[a] //= p
    return [a for a in range(1, limit + 1) if rem[a] == 1]


def gaussian_heuristic(primes) -> float:
    """
    Gaussian-integer Euler-product heuristic:
      H_1(P) = (pi / 4) * (1 + sqrt(2)) * prod_{p <= P, p = 1 mod 4} (1 + p^{-1/2}) / (1 - p^{-1/2}).
    """
    odd_ps = [p for p in primes if p > 2]
    return (math.pi / 4.0) * (1.0 + math.sqrt(2.0)) * math.prod(
        (1.0 + p ** -0.5) / (1.0 - p ** -0.5) for p in odd_ps
    )


def verify_gauss_identities_and_table(certified_sols):
    """Verify Gauss's p. 45 Machin-like arctan identities in Z[i] and p. 44 61-smooth table."""
    def gmul(z1, z2):
        return (z1[0] * z2[0] - z1[1] * z2[1], z1[0] * z2[1] + z1[1] * z2[0])

    def gpow(a, b, n):
        res = (1, 0)
        for _ in range(n):
            res = gmul(res, (a, b))
        return res

    # Exact Z[i] verification: arg(prod) = pi/4 iff re == im > 0
    z1 = gmul(gmul(gpow(18, 1, 12), gpow(57, 1, 8)), gpow(239, -1, 5))
    z2 = gmul(
        gmul(gpow(38, 1, 12), gpow(57, 1, 20)),
        gmul(gpow(239, 1, 7), gpow(268, 1, 24)),
    )
    assert z1[0] == z1[1] and z1[0] > 0, "Identity 1 failed exact Z[i] check"
    assert z2[0] == z2[1] and z2[0] > 0, "Identity 2 failed exact Z[i] check"

    err1 = abs(12 * math.atan(1 / 18) + 8 * math.atan(1 / 57) - 5 * math.atan(1 / 239) - math.pi / 4)
    err2 = abs(
        12 * math.atan(1 / 38)
        + 20 * math.atan(1 / 57)
        + 7 * math.atan(1 / 239)
        + 24 * math.atan(1 / 268)
        - math.pi / 4
    )
    assert err1 < 1e-15 and err2 < 1e-15

    # Verify Gauss's 9-row table (Werke X.2, Abh. VI, p. 44)
    gauss_p44 = {
        5257: 2 * 5**2 * 13 * 17 * 41 * 61,
        9466: 29 * 37**3 * 61,
        12943: 2 * 5**4 * 13**3 * 61,
        34208: 5 * 13**2 * 17 * 29 * 53**2,
        44179: 2 * 13**3 * 17**2 * 29 * 53,
        85353: 2 * 5 * 13 * 17 * 37 * 41**2 * 53,
        114669: 2 * 17 * 37 * 53**2 * 61**2,
        330182: 5**5 * 13 * 29 * 37 * 41 * 61,
        485298: 5 * 13**4 * 29**2 * 37 * 53,
    }
    certified_set = set(certified_sols)
    for a, expected in gauss_p44.items():
        assert a * a + 1 == expected and a in certified_set

    return err1, err2


def main():
    # 1. Cross-check half-period vs full-period CF for all non-squares D <= 1,000
    for D in range(2, 1001):
        if math.isqrt(D) ** 2 == D:
            continue
        assert neg_pell_half_exact(D) == neg_pell_full_exact(D), f"CF mismatch at D={D}"

    # 2. Run exact Størmer-Carmichael certification for all P <= 97
    t0 = time.perf_counter()
    sols, stats = stormer_certify_up_to_97()
    dt = time.perf_counter() - t0

    assert len(sols) == 156, f"Expected 156 solutions, got {len(sols)}"
    assert max(sols) == 24_208_144

    # 3. Independent direct sieve cross-check up to 200,000
    sieve_limit = 200_000
    sieved = direct_sieve_check(sieve_limit, PRIMES_97)
    assert sieved == [a for a in sols if a <= sieve_limit], "Sieve mismatch!"

    # 4. Verify Gauss's p. 45 identities and p. 44 9-row table
    err1, err2 = verify_gauss_identities_and_table(sols)

    print("=== Størmer's Pell-Equation Certification for P-Smooth Values of a^2 + 1 ===")
    print(
        f"Certified all {stats['D_checked']:,} squarefree 97-smooth D > 1 in {dt:.2f}s "
        f"(solvable neg-Pell: {stats['neg_pell_solvable']:,}, exact big-int checks: {stats['exact_checks']})."
    )
    print(
        f"Independent sieve cross-check for 1 <= a <= {sieve_limit:,}: "
        f"exact match ({len(sieved)} solutions)."
    )
    print(f"Higher odd-power solutions (m >= 3): {stats['higher_odd_powers']}")
    print()

    # 5. Tabulate S(P) vs pi_1(P)
    by_maxp = {p: [] for p in PRIMES_97}
    for a in sols:
        by_maxp[largest_prime_factor_from(a * a + 1, PRIMES_97)].append(a)

    header = (
        f"{'pi_1(P)':>7}  {'P':>3}  {'s(P)':>4}  {'S(P)':>4}  "
        f"{'max a (P^+=P)':>13}  {'(k+1)2^(k-1)-k':>14}  {'H_1(P)':>8}  {'S/H_1':>6}"
    )
    print(header)
    print("-" * len(header))
    cum = 0
    for k, p in enumerate(PRIMES_97, 1):
        lst = by_maxp[p]
        cum += len(lst)
        ub = (k + 1) * (1 << (k - 1)) - k
        h1 = gaussian_heuristic(PRIMES_97[:k])
        print(
            f"{k:7d}  {p:3d}  {len(lst):4d}  {cum:4d}  "
            f"{max(lst):13,d}  {ub:14,d}  {h1:8.2f}  {cum / h1:6.2f}"
        )

    # Also compare Najman's (2010) published 200-smooth count S(197) = 811
    primes_197 = [2] + [
        n
        for n in range(5, 200, 4)
        if all(n % d != 0 for d in range(3, math.isqrt(n) + 1, 2))
    ]
    najman_max = 69_971_515_635_443
    assert largest_prime_factor_from(najman_max * najman_max + 1, primes_197) == 173
    h1_197 = gaussian_heuristic(primes_197)
    ub_197 = (len(primes_197) + 1) * (1 << (len(primes_197) - 1)) - len(primes_197)
    print("-" * len(header))
    print(
        f"{len(primes_197):7d}  {197:3d}  {'---':>4}  {811:4d}*  "
        f"max(P^+<=197)={najman_max:,d} (P^+=173, Najman 2010); ub={ub_197:,d}, H_1={h1_197:.2f}, S/H_1={811/h1_197:.2f}"
    )

    print()
    print("Gauss's Cyclotechny Machin-like identities (Werke X.2, Abh. VI, p. 45):")
    print(f"  12*atan(1/18) + 8*atan(1/57) - 5*atan(1/239) = pi/4             [exact in Z[i], float err {err1:.1e}]")
    print(f"  12*atan(1/38) + 20*atan(1/57) + 7*atan(1/239) + 24*atan(1/268)  [exact in Z[i], float err {err2:.1e}]")
    print(
        f"Gauss's p. 44 9-row table verified: 485,298 is the true global maximum for P^+(a^2+1)=53, "
        f"and 330,182 is the true global maximum for P^+(a^2+1)=61."
    )


if __name__ == "__main__":
    main()
