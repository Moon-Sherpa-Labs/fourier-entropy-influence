"""Small exact utilities for frequency families."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'sampling'))
from common import *

from functools import lru_cache
from math import log1p,exp
L=log(2)

def families(n):
    elements=cube(n)
    for mask in cube(1<<n):
        yield tuple(z for z in elements if mask>>z&1)

@lru_cache(None)
def shat(B,u):
    return len({s&u for s in B})==1<<u.bit_count()

@lru_cache(None)
def rank(B,u):
    return max((v.bit_count() for v in subsets(u) if shat(B,v)),default=0)

def spaces(n):
    subs={frozenset([0])}
    for _ in range(n):
        new={V|{y^x for y in V} for V in subs for x in cube(n) if x not in V}
        if new<=subs:
            break
        subs.update(new)
    for V in sorted(subs,key=lambda W:(len(W),tuple(sorted(W)))):
        for C in sorted({tuple(sorted(x^v for v in V)) for x in cube(n)}):
            yield C,n+1-len(C).bit_length()

def poly_eval(P,t):
    return sum(v for j,v in P.items() if j&t==j)

def interpolate(A,n):
    @lru_cache(None)
    def lower(t):
        if shat(A,t):
            return {t:1}
        W=next(z for z in subsets(t) if all(a&t!=z for a in A))
        ans=Counter()
        for u in subsets(t^W):
            v=W|u
            if v==t:
                continue
            for w,x in lower(v).items():
                ans[w]-=x*(-1)**((t^v).bit_count())
        return ans
    rows={}
    for s in A:
        P=Counter()
        for x in subsets(((1<<n)-1)^s):
            for u,v in lower(s|x).items():
                P[u]+=v*(-1)**x.bit_count()
        rows[s]={k:j for k,j in P.items() if j}
    return rows

def dst(z,m):
    w=z%m
    return min(w,m-w)
