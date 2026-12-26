"""Starter experiment for Vol. II, Question 7 (Dirichlet 1851; Saffari-Vaughan 1977):
Equidistribution threshold p(n) for fractional parts {n/s}, 1 <= s <= p(n).

1. Verifies Dirichlet's 1849 constant 2 - log 4 and his 1851 median equation
   int_0^1 (1 - t^alpha)/(1 - t) dt = 1/2.
2. Demonstrates the Saffari-Vaughan (1977, Theorems 4-5) Dickman obstruction
   along n_y = lcm(1, ..., y), comparing the exact-divisor fraction and
   h(n_y, p; alpha)/p at p = floor((log n_y)^u) against Dickman's rho(u).
"""
import math
import sys

sys.stdout.reconfigure(encoding="utf-8", errors="replace")


def dirichlet_integral(alpha, terms=20000):
    """Evaluate int_0^1 (1 - t^alpha)/(1 - t) dt = sum_{k>=1} (1/k - 1/(k+alpha))."""
    # Exact tail correction via Euler-Maclaurin for k > terms
    s = sum(1.0 / k - 1.0 / (k + alpha) for k in range(1, terms + 1))
    # Tail approx alpha / (terms + 0.5)
    return s + alpha / (terms + 0.5)


def solve_median():
    lo, hi = 0.3, 0.5
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if dirichlet_integral(mid) < 0.5:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def dickman_rho_table(u_max=3.0, step=10000):
    """Integrate u * rho'(u) = -rho(u - 1) on [1, u_max] by trapezoid rule."""
    h = 1.0 / step
    m = int(round(u_max * step))
    rho = [1.0] * (m + 1)
    for i in range(step, m):
        u0 = i * h
        u1 = (i + 1) * h
        f0 = -rho[i - step] / u0
        f1 = -rho[i + 1 - step] / u1
        rho[i + 1] = rho[i] + 0.5 * h * (f0 + f1)
    return lambda u: rho[int(round(u * step))]


def main():
    print(f"Dirichlet 1849 limit (alpha=1/2, p=n): 2 - log 4 = {2.0 - math.log(4.0):.10f}")
    alpha_med = solve_median()
    print(f"Dirichlet 1851 median (int = 1/2):     alpha     = {alpha_med:.10f}  (printed 0.384686...)")

    rho = dickman_rho_table(3.0)
    for y in (100, 200):
        n_y = 1
        for k in range(1, y + 1):
            n_y = math.lcm(n_y, k)
        log_n = math.log(n_y)
        print(f"\nn_{y} = lcm(1..{y}), log(n_{y}) = {log_n:.4f}:")
        print(f"{'u':>4} {'p':>7} {'exact div/p':>12} {'rho(u)':>9} {'h(0.1)/p':>10} {'h(0.5)/p':>10}")
        for u in (1.0, 1.5, 2.0, 2.5):
            p = int(log_n ** u)
            if p > 120000:
                continue
            exact_div = 0
            h01 = 0
            h05 = 0
            for s in range(1, p + 1):
                r = n_y % s
                if r == 0:
                    exact_div += 1
                if 10 * r < s:
                    h01 += 1
                if 2 * r < s:
                    h05 += 1
            print(
                f"{u:4.1f} {p:7d} {exact_div/p:12.4f} {rho(u):9.4f} "
                f"{h01/p:10.4f} {h05/p:10.4f}"
            )


if __name__ == "__main__":
    main()
