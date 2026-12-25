from math import isqrt

def odd_solution(D):    # D > 0, D = 5 mod 8, not a square
    # continued fraction of (1 + sqrt D)/2, up to its first unit
    r = isqrt(D); P, Q, B0, B1 = 1, 2, 0, 1; a = (1 + r) // 2
    while True:
        P = a*Q - P; Q = (D - P*P) // Q
        if Q == 2:
            return B1 % 2 == 1
        a = (P + r) // Q; B0, B1 = B1, a*B1 + B0

print([D for D in range(5, 600, 8) if not odd_solution(D)])
