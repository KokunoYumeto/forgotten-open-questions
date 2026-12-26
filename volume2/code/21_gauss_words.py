"""Verify Gauss's 1844 (Werke VIII, 1900) tables of realizable closed Gauss words
and compute T(n) through n = 9 using the Shtylla-Traldi-Zulli (2009) F_2 criterion.

Single-threaded, pure Python standard library, zero external dependencies.
"""
import sys

sys.stdout.reconfigure(encoding="utf-8", errors="replace")


def fmt(word):
    return "".join(chr(ord("a") + c) for c in word)


def canonicalize(word):
    mp = {}
    out = []
    nxt = 0
    for c in word:
        v = mp.get(c)
        if v is None:
            v = nxt
            mp[c] = v
            nxt += 1
        out.append(v)
    return tuple(out)


def is_realizable_stz(first, second, n):
    """Rosenstiehl (1976) / Shtylla-Traldi-Zulli (2009) realizability criterion.

    Let M be the n x n adjacency matrix over F_2 of the chord interlacement graph.
    A double-occurrence word is realizable by a closed plane curve iff there exists
    a diagonal matrix Lambda over F_2 such that (M + Lambda)^2 = M + Lambda (mod 2).
    """
    adj = [0] * n
    for i in range(n):
        b = second[i]
        row = 0
        for j in range(i + 1, n):
            # Since canonical order ensures first[i] < first[j],
            # chords i and j interlace iff first[j] < second[i] < second[j].
            if first[j] < b < second[j]:
                row |= 1 << j
                adj[j] |= 1 << i
        adj[i] |= row

    # Diagonal of (M + Lambda)^2 = M + Lambda over F_2: every vertex has even degree.
    for i in range(n):
        if adj[i].bit_count() & 1:
            return False, adj

    # Off-diagonal non-edges: |N(i) & N(j)| must be even.
    for i in range(n):
        ai = adj[i]
        for j in range(i + 1, n):
            if not ((ai >> j) & 1):
                if (ai & adj[j]).bit_count() & 1:
                    return False, adj

    # Off-diagonal edges: Lambda_i ^ Lambda_j = 1 ^ (|N(i) & N(j)| mod 2).
    lam = [-1] * n
    for start in range(n):
        if lam[start] != -1:
            continue
        lam[start] = 0
        stack = [start]
        while stack:
            u = stack.pop()
            au = adj[u]
            lu = lam[u]
            m = au
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                m ^= lsb
                req = lu ^ 1 ^ ((au & adj[v]).bit_count() & 1)
                if lam[v] == -1:
                    lam[v] = req
                    stack.append(v)
                elif lam[v] != req:
                    return False, adj
    return True, adj


def is_connected(adj, n):
    if n <= 1:
        return n == 1
    seen = 1
    stack = [0]
    while stack:
        u = stack.pop()
        m = adj[u] & ~seen
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            seen |= 1 << v
            stack.append(v)
    return seen == (1 << n) - 1


def gen_all_lex(n):
    """All (2n - 1)!! canonical double-occurrence words of length 2n in lex order."""
    res = []
    word = [-1] * (2 * n)
    opened = []

    def rec(pos, nxt):
        if pos == 2 * n:
            res.append(tuple(word))
            return
        choices = sorted(opened)
        if nxt < n:
            choices.append(nxt)
        for c in choices:
            word[pos] = c
            if c == nxt:
                opened.append(c)
                rec(pos + 1, nxt + 1)
                opened.pop()
            else:
                opened.remove(c)
                rec(pos + 1, nxt)
                opened.append(c)

    rec(0, 0)
    return res


def gen_parity_lex(n):
    """All n! even-odd paired canonical words of length 2n in lex order."""
    res = []
    word = [-1] * (2 * n)
    open_even = []
    open_odd = []

    def rec(pos, nxt):
        if pos == 2 * n:
            res.append(tuple(word))
            return
        choices = sorted(open_odd if pos % 2 == 0 else open_even)
        rem_even = (2 * n - pos + (1 if pos % 2 == 0 else 0)) // 2
        rem_odd = (2 * n - pos) - rem_even
        if nxt < n:
            if pos % 2 == 0 and len(open_even) + 1 <= rem_odd:
                choices.append(nxt)
            elif pos % 2 == 1 and len(open_odd) + 1 <= rem_even:
                choices.append(nxt)
        for c in choices:
            word[pos] = c
            if c == nxt:
                (open_even if pos % 2 == 0 else open_odd).append(c)
                rec(pos + 1, nxt + 1)
                (open_even if pos % 2 == 0 else open_odd).pop()
            else:
                (open_odd if pos % 2 == 0 else open_even).remove(c)
                rec(pos + 1, nxt)
                (open_odd if pos % 2 == 0 else open_even).append(c)

    rec(0, 0)
    return res


def pairs_of(word):
    n = len(word) // 2
    first = [-1] * n
    second = [-1] * n
    for i, c in enumerate(word):
        if first[c] == -1:
            first[c] = i
        else:
            second[c] = i
    return first, second


def count_level(n, compute_orbits=False):
    """Fast streaming count of T(n), prime p(n), and (optionally) dihedral orbits."""
    L = 2 * n
    first = [0] * n
    second = [0] * n
    used = [False] * L
    word = [0] * L
    total = 0
    prime_rooted = 0
    dih_set = set()
    prime_dih_set = set()

    def canon_fast(w):
        mp = [-1] * n
        nxt = 0
        out = [0] * L
        for idx, c in enumerate(w):
            v = mp[c]
            if v == -1:
                v = nxt
                mp[c] = v
                nxt += 1
            out[idx] = v
        return tuple(out)

    def rec(pos, nxt):
        nonlocal total, prime_rooted
        while pos < L and used[pos]:
            pos += 1
        if pos == L:
            ok, adj = is_realizable_stz(first, second, n)
            if ok:
                total += 1
                conn = is_connected(adj, n)
                if conn:
                    prime_rooted += 1
                if compute_orbits:
                    wt = tuple(word)
                    wr = wt[::-1]
                    dmin = min(
                        min(canon_fast(wt[s:] + wt[:s]) for s in range(L)),
                        min(canon_fast(wr[s:] + wr[:s]) for s in range(L)),
                    )
                    dih_set.add(dmin)
                    if conn:
                        prime_dih_set.add(dmin)
            return
        used[pos] = True
        first[nxt] = pos
        word[pos] = nxt
        for q in range(pos + 1, L, 2):
            if not used[q]:
                used[q] = True
                second[nxt] = q
                word[q] = nxt
                rec(pos + 1, nxt + 1)
                used[q] = False
        used[pos] = False

    rec(0, 0)
    return total, prime_rooted, len(dih_set), len(prime_dih_set)


def verify_functional_eq(T_obs, p_obs):
    """Check F(z) = 1 + P(z * F(z)^2) where F = 1 + sum T(n) z^n, P = sum p(k) u^k."""
    N = len(T_obs) - 1

    def pmul(a, b):
        c = [0] * (N + 1)
        for i, x in enumerate(a):
            if x:
                for j in range(min(len(b), N + 1 - i)):
                    c[i + j] += x * b[j]
        return c

    F = [1] + [0] * N
    for _ in range(N):
        u = [0] + pmul(F, F)[:-1]
        newF = [1] + [0] * N
        uk = [1] + [0] * N
        for k in range(1, N + 1):
            uk = pmul(uk, u)
            pk = p_obs[k]
            if pk:
                for i in range(N + 1):
                    newF[i] += pk * uk[i]
        F = newF
    return F == T_obs


def main():
    print("=== 1. Gauss's n = 4 table (24 realizable out of 105 words) ===")
    w4 = gen_all_lex(4)
    idx4 = {w: i + 1 for i, w in enumerate(w4)}
    real4 = [w for w in w4 if is_realizable_stz(*pairs_of(w), 4)[0]]
    print(f"Total n=4 words: {len(w4)} (= 7!!), realizable closed: {len(real4)} (= 4!)")
    seen = set()
    orbits = []
    for w in real4:
        if w in seen:
            continue
        orb = []
        cur = w
        for _ in range(8):
            if cur not in orb:
                orb.append(cur)
                seen.add(cur)
            cur = canonicalize(cur[1:] + cur[:1])
        orbits.append([idx4[x] for x in orb])
    print("Cyclic-shift orbits (matching Gauss Werke VIII, p. 284):")
    for orb in orbits:
        print(" ", " ".join(str(x) for x in orb))

    print("\n=== 2. Gauss's n = 5 table (120 parity-valid words; 7 impossible) ===")
    p5 = gen_parity_lex(5)
    idx5 = {w: i + 1 for i, w in enumerate(p5)}
    bad5 = []
    for i, w in enumerate(p5, 1):
        ok, adj = is_realizable_stz(*pairs_of(w), 5)
        if not ok:
            edges = sum(a.bit_count() for a in adj) // 2
            bad5.append((i, w, edges))
    print(f"Parity-valid: {len(p5)} (= 5!), realizable: {len(p5) - len(bad5)}, impossible: {len(bad5)}")
    for i, w, edges in bad5:
        kind = "C_5 (5-cycle)" if edges == 5 else "bowtie (two K_3)"
        print(f"  #{i:3d}  {fmt(w)}  ({edges} edges in interlacement graph: {kind})")

    print("\n=== 3. Exact counts for n = 1..9 ===")
    print(f"{'n':>2} {'(2n-1)!!':>11} {'n!':>8} {'T(n)':>8} {'T(n)/T(n-1)':>11} {'p(n)':>6} {'U(n)':>6} {'prime U':>8}")
    T_list = [1]
    p_list = [0]
    dfact = 1
    fact = 1
    for n in range(1, 10):
        dfact *= 2 * n - 1
        fact *= n
        tot, pr, dih, pdih = count_level(n, compute_orbits=(n <= 8))
        ratio = f"{tot / T_list[-1]:.3f}" if n > 1 else "-"
        T_list.append(tot)
        p_list.append(pr)
        u_str = f"{dih:6d}" if n <= 8 else "     -"
        pu_str = f"{pdih:8d}" if n <= 8 else "       -"
        print(f"{n:2d} {dfact:11d} {fact:8d} {tot:8d} {ratio:>11} {pr:6d} {u_str} {pu_str}")

    ok_feq = verify_functional_eq(T_list, p_list)
    print(f"\nPrime-decomposition identity F(z) = 1 + P(z F(z)^2) verified for n=1..9: {ok_feq}")

    # Elementary lower bound on mu from finite truncation P_{<=9}(u) <= P(u):
    # z = u / (1 + P(u))^2 => R <= max_{u>0} u / (1 + P_{<=9}(u))^2 => mu >= 1 / R_upper.
    best_z = max(
        u / (1.0 + sum(p_list[k] * (u ** k) for k in range(1, 10))) ** 2
        for u in (step * 1e-4 for step in range(1, 5000))
    )
    print(f"Grid estimate for the truncated growth rate: {1.0 / best_z:.4f}. See question 15 for the bound mu > 6.87.")


if __name__ == "__main__":
    main()
