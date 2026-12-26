"""Starter experiment for Vol. II, Question 6 (Eisenstein 1850):
Norm-Euclideanity of cyclotomic rings Z[zeta_n].

1. Verifies Eisenstein's 1850 rounding bound for Z[zeta_8] (max norm 1/2 at
   the worst half-integer corner (1+i)(1+omega)/2).
2. Tests naive coordinate rounding in the power basis 1, zeta_n, ..., zeta_n^(phi(n)-1)
   across cyclotomic conductors, illustrating Kaiblinger's theorem (2011) that
   simple coordinate rounding works if and only if n in {1, 3, 4, 8, 12}.
3. Summarizes the 30 class-number-1 conductors n != 2 (mod 4) (Masley-Montgomery 1976):
   14 proved norm-Euclidean, 1 disproved (n = 32, Lenstra 1974/1975), 15 open.
"""
import cmath
import math
import sys

sys.stdout.reconfigure(encoding="utf-8", errors="replace")


def cyclotomic_norm(n, coeffs):
    """Exact field norm N_{Q(zeta_n)/Q}(sum_j coeffs[j] * zeta_n^j)."""
    units = [k for k in range(1, n + 1) if math.gcd(k, n) == 1]
    prod = 1.0 + 0.0j
    for k in units:
        z = cmath.exp(2j * math.pi * k / n)
        val = 0.0j
        zj = 1.0 + 0.0j
        for c in coeffs:
            val += c * zj
            zj *= z
        prod *= val
    return abs(prod.real)


def main():
    # 1. Exact check of Eisenstein's Z[zeta_8] half-integer corners
    max_corner = 0.0
    for mask in range(16):
        c = [0.5 if (mask >> j) & 1 else 0.0 for j in range(4)]
        # minimize norm over nearest integer lattice shifts
        best = min(
            cyclotomic_norm(8, [c[0] - i0, c[1] - i1, c[2] - i2, c[3] - i3])
            for i0 in (0, 1)
            for i1 in (0, 1)
            for i2 in (0, 1)
            for i3 in (0, 1)
        )
        max_corner = max(max_corner, best)
    print(f"Z[zeta_8] max minimum-norm over all 16 half-integer corners: {max_corner:.6f}")

    # 2. Naive power-basis rounding corners in {-1/2, +1/2}^phi(n)
    # Use Gray-code incremental evaluation for exact check up to phi = 18
    print("\nNaive power-basis rounding (exact max over all 2^phi(n) corners in {-1/2, +1/2}^phi(n)):")
    print(f"{'n':>3} {'phi(n)':>6} {'max |N(corner)|':>18} {'status':>18}")
    proved = {1, 3, 4, 5, 7, 8, 9, 11, 12, 13, 15, 16, 20, 24}
    disproved = {32}
    for n in [3, 4, 5, 7, 8, 9, 11, 12, 13, 15, 16, 17, 19, 20, 21, 24, 32]:
        units = [k for k in range(1, n + 1) if math.gcd(k, n) == 1]
        phi = len(units)
        # Precompute z_u^j for each embedding u and basis index j
        z_pow = [
            [cmath.exp(2j * math.pi * k * j / n) for k in units]
            for j in range(phi)
        ]
        # Start at all -1/2; walk Gray code over half the hypercube (by x -> -x symmetry)
        vals = [-0.5 * sum(z_pow[j][u] for j in range(phi)) for u in range(phi)]
        bits = [0] * phi
        best = abs(math.prod(vals).real)
        half = 1 << (phi - 1)
        for step in range(1, half):
            # index of lowest set bit of step gives Gray-code flip position
            j = (step & -step).bit_length() - 1
            delta = 1.0 if bits[j] == 0 else -1.0
            bits[j] ^= 1
            zp = z_pow[j]
            prod = 1.0 + 0.0j
            for u in range(phi):
                vals[u] += delta * zp[u]
                prod *= vals[u]
            norm_val = abs(prod.real)
            if norm_val > best:
                best = norm_val
        tag = "norm-Euclidean" if n in proved else ("NOT norm-Eucl." if n in disproved else "OPEN")
        print(f"{n:3d} {phi:6d} {best:18.4f} {tag:>18}")

    # 3. Complete partition of the 30 class-number-1 conductors n != 2 (mod 4)
    all_30 = [1, 3, 4, 5, 7, 8, 9, 11, 12, 13, 15, 16, 17, 19, 20,
              21, 24, 25, 27, 28, 32, 33, 35, 36, 40, 44, 45, 48, 60, 84]
    open_15 = [n for n in all_30 if n not in proved and n not in disproved]
    print(f"\nClass-number-1 conductors (n != 2 mod 4): {len(all_30)} total")
    print(f"  Proved norm-Euclidean ({len(proved)}): {sorted(proved)}")
    print(f"  Proved NOT norm-Euclidean ({len(disproved)}): {sorted(disproved)}")
    print(f"  Open ({len(open_15)}): {open_15}")


if __name__ == "__main__":
    main()
