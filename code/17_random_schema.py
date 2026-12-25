"""A random schema n_4 (n points, n lines, 4 on 4, two lines share at most one point), and how much of it a ruler can draw.
Place the elements one after another. An element with at most two placed neighbours can be drawn without luck: anywhere (0),
on a line or through a point (1), as an intersection or join (2). A third and a fourth placed neighbour are incidences left to luck.
python 17_random_schema.py [n]"""
import random, sys

def schema(n, rnd):                               # start from the cyclic schema {0,1,4,6} + i and exchange points between lines
    L = [{i % n, (i + 1) % n, (i + 4) % n, (i + 6) % n} for i in range(n)]; T = [set() for _ in range(n)]
    for l, S in enumerate(L):
        for p in S: T[p].add(l)
    done = 0
    while done < 40 * n:
        l, m = rnd.sample(range(n), 2); p, q = rnd.choice(sorted(L[l])), rnd.choice(sorted(L[m]))
        if p in L[m] or q in L[l]: continue
        L[l].remove(p); L[m].remove(q); T[p].remove(l); T[q].remove(m)
        if all(len(L[l] & L[k]) == 0 for k in T[q]) and all(len(L[m] & L[k]) == 0 for k in T[p]): a, b, done = q, p, done + 1
        else: a, b = p, q
        L[l].add(a); L[m].add(b); T[a].add(l); T[b].add(m)
    assert all(len(S) == 4 for S in L + T) and all(len(L[i] & L[j]) < 2 for i in range(n) for j in range(i))
    return L, T

def left_to_luck(L, T, rnd):                      # greedy order: whoever has two placed neighbours comes next
    n = len(L); nb = {('r', l): [('p', p) for p in L[l]] for l in range(n)}; nb.update({('p', p): [('r', l) for l in T[p]] for p in range(n)})
    c, todo, luck = {x: 0 for x in nb}, set(nb), 0
    B = [set() for _ in range(5)]; B[0] = set(nb)
    while todo:
        k = next(k for k in (2, 3, 4, 1, 0) if B[k])
        if k == 1:                                # prefer a neighbour of elements that already have one placed neighbour
            x = max(rnd.sample(sorted(B[1]), min(30, len(B[1]))), key=lambda y: sum(c[z] == 1 for z in nb[y] if z in todo))
        else: x = rnd.choice(sorted(B[k]))
        B[k].remove(x); todo.remove(x); luck += max(0, k - 2)
        for z in nb[x]:
            if z in todo: B[c[z]].remove(z); c[z] += 1; B[c[z]].add(z)
    return luck

if __name__ == '__main__':
    rnd = random.Random(1)
    for n in ([int(sys.argv[1])] if len(sys.argv) > 1 else [18, 50, 100, 200, 400]):
        r = [min(left_to_luck(*S, rnd) for _ in range(20)) for S in (schema(n, rnd) for _ in range(5))]
        print(n, 'incidences', 4 * n, 'left to luck', r, 'avg', sum(r) / 5, 'share', f'{100 * sum(r) / 5 / (4 * n):.1f}%')
