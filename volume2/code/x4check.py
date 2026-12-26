"""Independent check of the permutation and crossing calculations on pp. 44-45.
The finite orbit computation is exhaustive. The ray test is a regression test
for the general argument in the booklet.
"""
from itertools import permutations
from collections import Counter
from math import gcd
from functools import lru_cache
import json

D = tuple(range(6))
R = (1,3,5,0,2,4)
U = (2,4,1,5,3,0)
def mul(p,q): return tuple(p[i] for i in q)
def inv(p): return tuple(p.index(i) for i in D)
def vertex(p,q): return mul(mul(q,p),mul(inv(q),inv(p)))
def typ(p):
    left=set(D)
    parts=[]
    while left:
        k=min(left)
        n=0
        while k in left:
            left.remove(k)
            n+=1
            k=p[k]
        parts.append(n)
    return tuple(sorted(parts,reverse=True))
labels=[(p,inv(p)) for p in permutations(D)]
@lru_cache(None)
def canon(r,u):
    return min((mul(p,mul(r,t)),mul(p,mul(u,t))) for p,t in labels)
def neighbors(r,u):
    return [canon(r,mul(u,r)),canon(inv(u),r)]
def digits(p):
    return ''.join(map(str,p))

assert vertex(R,U)==R
root=canon(R,U)
orb=[root]
for item in orb:
    for s in neighbors(*item):
        if s not in orb: orb.append(s)
stats=Counter()
data=[]
for i,(r,u) in enumerate(orb):
    v=vertex(r,u)
    assert typ(v)==(3,3)
    turns=[j for j in D if r[j]==v[j]]
    stats[(typ(r),len(turns))]+=1
    assert (len(turns)==6 if i==0 else len(turns)==0)
    data.append([i,digits(r),digits(u),*[orb.index(k) for k in neighbors(r,u)],len(turns)])
assert len(orb)==12
minus=[p for p,t in labels if mul(p,mul(R,t))==inv(R) and mul(p,mul(U,t))==inv(U) and mul(p,p)==D]
assert minus
z0={0,1,3}
swaps=[p for p in minus if all((i in z0)!=(U[R[p[i]]] in z0) for i in D)]
assert swaps
grid=((0,1,3),(2,4,5))
k_of={s:k for row in grid for k,s in enumerate(row)}
for b in range(2):
    for k,i in enumerate(grid[b]):
        assert R[i]==grid[b][(k+1-2*b)%3] and U[i]==grid[1-b][(k+b)%3]
def direct(a,h):
    """Walk in time order across vertical and horizontal unit edges.
    Track actual square indices. Include neither endpoint in the crossings.
    Use the quadrant on the left of the upward exit when a is negative.
    """
    s=grid[0][2]
    if a<0: s=inv(R)[s]
    step=R if a>0 else inv(R)
    w=abs(a)
    x=y=1
    hits=[]
    while x<w or y<h:
        if x*h<y*w:
            s=step[s]
            x+=1
        else:
            assert x*h>y*w
            s=U[s]
            if y%2==0:
                assert s in grid[0]
                hits.append(k_of[s])
            y+=1
    # Southwest quadrant at the terminal vertex comes from U^-1 R^-1 of the sheet.
    # Southeast comes from R U^-1 R^-1. Invert that identification.
    ll=R[U[s if a>0 else inv(R)[s]]]
    assert ll in grid[0]
    return hits,k_of[ll]

tested=eligible=0
for m in range(1,51):
    h=2*m
    for a in range(-150,151):
        if gcd(a,h)!=1: continue
        hits,arrival=direct(a,h)
        b=[a*j//h for j in range(h+1)]
        S=[0]
        for j in range(0,h,2):
            S.append(S[-1]+2*b[j+1]-b[j]-b[j+2])
        assert S[m]==-1 and S[1] in (0,-1)
        if m>1: assert S[1]==S[m-1]
        assert hits==[(2+r+S[r])%3 for r in range(1,m)]
        assert arrival==m%3
        tested+=1
        if not arrival:
            eligible+=1
            assert hits[0]==0 or hits[-1]==0
print(json.dumps(dict(columns=['index','R','U','T','S','turns'],orbit=data,frequency={str(k):v for k,v in stats.items()},half_turns=[digits(p) for p in swaps],test_pairs=tested,eligible=eligible),indent=2))
