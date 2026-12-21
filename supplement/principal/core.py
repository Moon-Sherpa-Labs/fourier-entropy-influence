"""Small Walsh calculations only. Use raw sums, then divide by cube sizes."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'lattice'))
from helper import *

L=log(2)

def embed(values,m):
    V=1<<m
    par=[u for u in cube(m) if not u.bit_count()%2]
    neg=[u for u in cube(m) if u.bit_count()%2]
    rank={s:j for j,s in enumerate(par+neg)}
    need(max(map(abs,values))<=V//2)
    return [(1-2*(u.bit_count()%2))*(1 if rank[u]<V//2+v else -1)
            for v in values for u in cube(m)]

def diffs(g):
    for x,u in enumerate(g):
        for i in range(len(g).bit_length()-1):
            yield abs(u-g[x^(1<<i)])

def grid(values,m):
    n=len(values).bit_length()-1
    d0=1<<(m-1)
    size=1<<n
    g=[Fr(z,d0) for z in values]
    q=sum(x*x for x in g)/size
    s=[Fr(x,(size*d0)**2) for x in weights(values)]
    need(sum(s)==q)
    W=total(s)
    J=sum(diffs(g),Fr(0))/(2*size)
    need(W==sum((u*u for u in diffs(g)),Fr(0))/(4*size) and W<=J)
    if not q:
        return q,W,J,0.
    T=fsum(eta(x) for x in s)
    d=W/q
    K=fsum(x*z.bit_count()*log(z.bit_count()) for z,x in enumerate(s) if z)
    b=-log(q)
    eq(T,q*(H(s)+b))
    le(b,2*d+2*(m-1)*L)
    if W:
        le(T/(W+m*q),(d*(log(n)+3-log(d))+2*m*L)/(d+m))
        ed=fsum(eta(u*u/4) for u in diffs(g))/size
        le(T-eta(s[0]),2*K+15*W+ed)
        le(ed,2*W*log(J/W))
        le(fsum(p*max(0,-log(p)-2*z.bit_count()*(log(z.bit_count())+(m-1)*L))
                for z,p in enumerate(s) if z and p),16*W)
    return q,W,J,T
