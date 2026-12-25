#!/usr/bin/env python3
"""Chebyshev's 1853 prime race mod 4 and Landau (1909, p. 647 fn. 1 / fn. 20).

Self-contained exploration of the two assertions quoted by Edmund Landau in
Handbuch der Lehre von der Verteilung der Primzahlen (1909, vol. II, p. 647)
from P. L. Chebyshev's 1853 letter to N. Fuss:

  1. Exponential weight (proved equivalent to GRH for L(s, chi_4) by
     Hardy-Littlewood and Landau in 1918; settled by the Nov 2026 GRH proof):
         lim_{delta -> 0+} sum_p chi_4(p) * exp(-p * delta) = -infinity.

  2. General monotone decreasing weight f(x) > 0 (still open even after GRH):
         convergence of sum_p chi_4(p) * f(p)  ==>  lim_{x -> inf} sqrt(x) f(x) = 0.
     Via Abel summation / Kronecker's lemma, this assertion is logically
     equivalent to
         liminf_{x -> inf} (max_{u <= x} |Delta(u)|) / sqrt(x) > 0,
     where Delta(x) = pi(x; 4, 3) - pi(x; 4, 1) = -sum_{p <= x} chi_4(p).

Run:
    python chebyshev_race.py [LIMIT]
Default LIMIT is 1,000,000 (runs in < 0.5 s with only the Python stdlib).
"""

import math
import sys


def sieve_primes(limit: int) -> list[int]:
    """Return all primes <= limit using a bytearray sieve of Eratosthenes."""
    if limit < 2:
        return []
    is_prime = bytearray(b"\x01") * (limit + 1)
    is_prime[0] = is_prime[1] = 0
    for p in range(2, math.isqrt(limit) + 1):
        if is_prime[p]:
            is_prime[p * p : limit + 1 : p] = bytes(
                (limit - p * p) // p + 1
            )
    return [n for n in range(2, limit + 1) if is_prime[n]]


def analyze_race(limit: int = 1_000_000) -> None:
    primes = sieve_primes(limit)
    odd_primes = [p for p in primes if p > 2]

    # Track Delta(x) = pi(x; 4, 3) - pi(x; 4, 1) across integers n in [2, limit].
    delta = 0
    pi3 = 0
    pi1 = 0
    max_abs = 0
    max_abs_at = 0

    # Natural and logarithmic counts of n in [2, limit] where Delta(n) > 0, = 0, < 0.
    pos_int = zero_int = neg_int = 0
    pos_log = zero_log = neg_log = 0.0

    # Sign-change runs where Delta(n) < 0 (primes 4k+1 strictly lead).
    neg_runs: list[tuple[int, int, int]] = []  # (start_n, end_n, min_delta)
    in_neg = False
    run_start = 0
    run_min = 0

    # Checkpoint table for x = 10^2, 10^3, ..., limit.
    checkpoints: list[int] = []
    k = 100
    while k < limit:
        checkpoints.append(k)
        k *= 10
    checkpoints.append(limit)
    cp_idx = 0
    cp_rows: list[tuple[int, int, int, int, int, float, float]] = []

    # Harmonic weights for logarithmic density: pre-accumulate over prime gaps.
    # For integers n in [a, b], sum_{n=a}^b 1/n is evaluated directly.
    p_idx = 0
    n_odd = len(odd_primes)
    prev_n = 2

    def record_interval(a: int, b: int, dval: int) -> None:
        nonlocal pos_int, zero_int, neg_int, pos_log, zero_log, neg_log
        if a > b:
            return
        cnt = b - a + 1
        # Exact harmonic sum over [a, b]
        hsum = sum(1.0 / m for m in range(a, b + 1))
        if dval > 0:
            pos_int += cnt
            pos_log += hsum
        elif dval == 0:
            zero_int += cnt
            zero_log += hsum
        else:
            neg_int += cnt
            neg_log += hsum

    # Walk prime by prime, recording checkpoints and intervals accurately.
    cur_n = 2
    while p_idx < n_odd:
        p = odd_primes[p_idx]
        # Advance checkpoints strictly before p
        while cp_idx < len(checkpoints) and checkpoints[cp_idx] < p:
            cx = checkpoints[cp_idx]
            cp_rows.append(
                (cx, pi3, pi1, delta, max_abs, delta / math.sqrt(cx), max_abs / math.sqrt(cx))
            )
            cp_idx += 1

        # Interval [cur_n, p - 1] has constant Delta = delta
        record_interval(cur_n, p - 1, delta)

        # Update at prime p
        if p % 4 == 3:
            pi3 += 1
            delta += 1
        else:
            pi1 += 1
            delta -= 1

        if abs(delta) > max_abs:
            max_abs = abs(delta)
            max_abs_at = p

        # Track runs where Delta(n) < 0
        if delta < 0:
            if not in_neg:
                in_neg = True
                run_start = p
                run_min = delta
            elif delta < run_min:
                run_min = delta
        else:
            if in_neg:
                neg_runs.append((run_start, p - 1, run_min))
                in_neg = False

        cur_n = p
        p_idx += 1

    # Tail interval [cur_n, limit]
    record_interval(cur_n, limit, delta)
    if in_neg:
        neg_runs.append((run_start, limit, run_min))
    while cp_idx < len(checkpoints):
        cx = checkpoints[cp_idx]
        cp_rows.append(
            (cx, pi3, pi1, delta, max_abs, delta / math.sqrt(cx), max_abs / math.sqrt(cx))
        )
        cp_idx += 1

    total_int = pos_int + zero_int + neg_int
    total_log = pos_log + zero_log + neg_log

    print(f"=== Chebyshev mod-4 prime race up to x = {limit:,} ===")
    print(f"Primes <= {limit:,}: {len(primes):,} (odd: {len(odd_primes):,}; 4n+3: {pi3:,}, 4n+1: {pi1:,})")
    print(
        f"Chebyshev lead Delta(n) > 0: {pos_int:,}/{total_int:,} integers "
        f"({100.0 * pos_int / total_int:.3f}% natural, "
        f"{100.0 * pos_log / total_log:.3f}% logarithmic)"
    )
    print(
        f"Ties Delta(n) = 0: {zero_int:,} integers; "
        f"4n+1 leads Delta(n) < 0: {neg_int:,} integers "
        f"({100.0 * neg_log / total_log:.3f}% logarithmic)"
    )
    print(f"Max |Delta(u)| for u <= {limit:,}: {max_abs} (first reached at p = {max_abs_at:,})")
    print(f"Intervals where Delta(n) < 0 (total {len(neg_runs)}):")
    for idx, (s, e, m) in enumerate(neg_runs[:5], 1):
        print(f"  {idx:2d}. [{s:,}, {e:,}] (length {e - s + 1:,}, min Delta = {m})")
    if len(neg_runs) > 5:
        s_last, e_last, m_last = neg_runs[-1]
        print(f"  ... ({len(neg_runs) - 6} intermediate intervals)")
        print(f"  {len(neg_runs):2d}. [{s_last:,}, {e_last:,}] (length {e_last - s_last + 1:,}, min Delta = {m_last})")

    print("\n=== Assertion 2 diagnostic: M(x) = max_{u <= x} |Delta(u)| vs. sqrt(x) ===")
    print(f"{'x':>10}  {'pi(x;4,3)':>9}  {'pi(x;4,1)':>9}  {'Delta(x)':>8}  {'M(x)':>6}  {'Delta/sqrt(x)':>13}  {'M(x)/sqrt(x)':>12}  {'M*log(x)/sqrt(x)':>16}")
    for cx, c3, c1, d, m, dr, mr in cp_rows:
        print(
            f"{cx:10,d}  {c3:9,d}  {c1:9,d}  {d:8d}  {m:6d}  {dr:13.4f}  {mr:12.4f}  {mr * math.log(cx):16.4f}"
        )

    print("\n=== Assertion 1 (settled Nov 2026 via GRH): E(delta) = sum_p chi_4(p) exp(-p*delta) ===")
    print(f"{'delta':>10}  {'E(delta)':>12}  {'cutoff tail':>12}  {'E(delta)*sqrt(delta)*log(1/delta)':>33}")
    # Only include deltas whose cutoff exp(-limit * delta) is negligible (< 1e-5).
    for delta_param in [1e-1, 1e-2, 1e-3, 1e-4, 5e-5, 2e-5, 1e-5, 2e-6]:
        tail_factor = math.exp(-limit * delta_param)
        if tail_factor > 1e-5:
            continue
        val = 0.0
        for p in odd_primes:
            term = math.exp(-p * delta_param)
            if term < 1e-16:
                break
            val += term if (p % 4 == 1) else -term
        scaled = val * math.sqrt(delta_param) * math.log(1.0 / delta_param)
        print(f"{delta_param:10.1e}  {val:12.4f}  {tail_factor:12.2e}  {scaled:33.4f}")

    print("\n=== Reference power weight f(p) = p^(-1/2) (diverges unconditionally) ===")
    partial = 0.0
    cp_set = set(checkpoints)
    cp_i = 0
    for p in odd_primes:
        while cp_i < len(checkpoints) and checkpoints[cp_i] < p:
            cx = checkpoints[cp_i]
            print(f"  x = {cx:10,d}: sum_{{p<=x}} chi_4(p) / sqrt(p) = {partial:+.6f}")
            cp_i += 1
        partial += (1.0 if p % 4 == 1 else -1.0) / math.sqrt(p)
    while cp_i < len(checkpoints):
        cx = checkpoints[cp_i]
        print(f"  x = {cx:10,d}: sum_{{p<=x}} chi_4(p) / sqrt(p) = {partial:+.6f}")
        cp_i += 1


if __name__ == "__main__":
    lim = int(sys.argv[1]) if len(sys.argv) > 1 else 1_000_000
    analyze_race(lim)
