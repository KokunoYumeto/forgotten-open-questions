"""Five Families Around a Well (Nine Chapters 8.13) & Kurepa's left-factorial conjecture.
Checks gcd(m! + (-1)^m, D(m)) for m = 2..500, and verifies that for odd primes p,
p | gcd((p-1)! + 1, D(p-1)) iff p | !p = 0! + 1! + ... + (p-1)!. CC0 1.0."""
import math

def derangement(m):
    d = 1
    for k in range(1, m + 1):
        d = k * d + (-1 if k % 2 else 1)
    return d

def is_prime(n):
    if n < 2: return False
    for p in range(2, math.isqrt(n) + 1):
        if n % p == 0: return False
    return True

print("m   depth = m!+(-1)^m   first rope D(m)   gcd")
for m in range(2, 13):
    depth = math.factorial(m) + (-1)**m
    dm = derangement(m)
    print(f"{m:2d}  {depth:18d}  {dm:16d}  {math.gcd(depth, dm)}")

reducible = []
for m in range(2, 501):
    depth = math.factorial(m) + (-1)**m
    dm = derangement(m)
    g = math.gcd(depth, dm)
    if g > 1:
        reducible.append((m, g))
print("\nAll m in [2, 500] with gcd(m!+(-1)^m, D(m)) > 1:", reducible)

# Verify exact Wilson + left-factorial equivalence for all odd primes p < 500
for p in range(3, 500, 2):
    if not is_prime(p): continue
    left_fact = sum(math.factorial(k) for k in range(p)) % p
    dm_mod = derangement(p - 1) % p
    assert dm_mod == left_fact, (p, dm_mod, left_fact)
    assert left_fact != 0, f"Kurepa counterexample at p={p}!"
print("Verified D(p-1) == !p (mod p) != 0 for all odd primes p < 500.")
