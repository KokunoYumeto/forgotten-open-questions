"""Steinitz's three cases (dissertation, Breslau 1894, sections 4, 9, 18) for a configuration n_3 given by its lines.
A decomposition is a perfect matching of the point-line graph (one point set apart on every line); the other incidences form polygons.
An arrangement puts the polygons in a row, each written point, line, point, ..., line, so that the point set apart on the
last line of every polygon but the last lies in a later polygon (section 4).
python 16_steinitz_cases.py        checks Steinitz's own examples, counts the cases for small n_3, shows a decomposition that always gives III"""

def matchings(lines, i=0, used=()):
    if i == len(lines): yield list(used); return
    for p in lines[i]:
        if p not in used: yield from matchings(lines, i + 1, used + (p,))

def polygons(lines, apart):                      # cycles of the graph without the matching, as lists [point, line, point, line, ...]
    on = {}
    for l, L in enumerate(lines):
        for p in L:
            if p != apart[l]: on.setdefault(p, []).append(l)
    out, seen = [], set()
    for p0 in on:
        if p0 in seen: continue
        p, l, c = p0, on[p0][0], []
        while True:
            seen.add(p); c += [('p', p), ('r', l)]
            p = next(q for q in lines[l] if q not in (p, apart[l])); l = next(m for m in on[p] if m != l)
            if p == p0: break
        out.append(c)
    return out

def arrangements(lines, apart):
    P = polygons(lines, apart); where = {x: i for i, c in enumerate(P) for x in c}
    def turned(c):                               # every way to write a polygon from a point to a line
        for d in (c, [c[0]] + c[:0:-1]):
            for s in range(0, len(d), 2): yield d[s:] + d[:s]
    def go(left, row):
        if not left: yield row; return
        for i in left:
            no_chord = len(left) == 1 and row and all(where[('p', apart[x[1]])] != i for x in P[i] if x[0] == 'r')
            for c in turned(P[i]):
                if len(left) > 1 and where[('p', apart[c[-1][1]])] not in left - {i}: continue
                if no_chord and c[0] != ('p', apart[row[-1][1]]): continue
                yield from go(left - {i}, row + c)
    yield from go(frozenset(range(len(P))), [])

def case(lines, row, show=False):
    at = {x: i for i, x in enumerate(row)}; nb = {x: [] for x in row}
    for l, L in enumerate(lines):
        for p in L: nb['r', l].append(at['p', p]); nb['p', p].append(at['r', l])
    before = [sum(j < i for j in nb[x]) for i, x in enumerate(row)]
    i, h = [k for k in range(len(row) - 1, -1, -1) if before[k] < 2][:2]          # the last two elements not yet determined
    if before[i] == 0 or before[h] == 0: return 'set aside'                       # Steinitz removes these by turning the last polygon
    eta = lambda k: max(j for j in nb[row[k]] if j != k + 1)                      # the later neighbour that is not the next element
    assert eta(h) != i
    if show: print('   eps_h, eps_i, eta_h, eta_i =', *[x[1] if x[0] == 'p' else lines[x[1]] for x in (row[h], row[i], row[eta(h)], row[eta(i)])])
    return 'III' if eta(h) < i else 'I' if eta(h) < eta(i) else 'II'

def count(lines, only=None):
    n = {}
    for M in ([only] if only else matchings(lines)):
        for row in arrangements(lines, M): c = case(lines, row); n[c] = n.get(c, 0) + 1
    return dict(sorted(n.items()))

if __name__ == '__main__':
    # Steinitz's three arrangements of his 20_3 (p. 44-45; the misprints 7, 8 for 17, 18 in the third are corrected)
    first3, eight = ['10 3 12', '18 5 13', '5 13 18'], ['7 14 8 16 13 5 2 15', '20 6 19 12 4 7 14 11', '6 19 12 4 7 14 11 20']
    for name, blocks in (('I', [first3, eight, ['19 1 6 17 4 20 11 9 18', '15 3 10 8 1 9 17 16 2', '3 10 8 1 9 17 16 2 15']]),
                         ('II', [first3, eight, ['11 9 18 19 1 6 17 4 20', '17 16 2 15 3 10 8 1 9', '16 2 15 3 10 8 1 9 17']]),
                         ('III', [eight, ['19 1 6 17 4 20 11 9 18', '15 3 10 8 1 9 17 16 2', '3 10 8 1 9 17 16 2 15'], first3])):
        col = [t for b in blocks for t in zip(*[[int(x) for x in r.split()] for r in b])]
        row = [x for k, (r, p, q) in enumerate(col) for x in (('p', p), ('r', k))]
        assert sorted(r for r, p, q in col) == list(range(1, 21)); print('Steinitz says', name, '| found', case(col, row, True))
    for n in range(7, 11): print('cyclic', n, count([(i, (i + 1) % n, (i + 3) % n) for i in range(n)]))
    print('Desargues', count([(1,2,3),(1,4,5),(1,6,7),(2,4,8),(2,6,9),(3,5,8),(3,7,9),(4,6,10),(5,7,10),(8,9,10)]))
    # n = 20: two ten-gons 0..9 and 10..19; line i joins i and i+1 and passes through a[i], line i' joins i' and (i+1)' and passes through b[i]
    a, b = [3, 11, 19, 18, 14, 15, 4, 12, 10, 7], [13, 6, 9, 16, 8, 0, 2, 5, 1, 17]
    G = [(i, (i + 1) % 10, a[i]) for i in range(10)] + [(10 + i, 10 + (i + 1) % 10, b[i]) for i in range(10)]
    assert all(len(set(x) & set(y)) < 2 for x in G for y in G if x != y) and all(sum(p in x for x in G) == 3 for p in range(20))
    good = lambda M: any(case(G, row) in ('I', 'II') for row in arrangements(G, M)); D = [good(M) for M in matchings(G)]
    print('two ten-gons', count(G, a + b), '| decompositions', len(D), 'that can avoid III', sum(D))
