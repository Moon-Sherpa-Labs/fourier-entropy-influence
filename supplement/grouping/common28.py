"""Common small-cube checks, one process, Python standard library only."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'spacings'))
from common27 import *
from math import log1p, expm1, ceil

def size(s):
    return s.bit_count()

def hb(x):
    return eta(x)+eta(1-x)

def square(w):
    d=sum(w)
    return {s:Fr(x,d) for s,x in polar(w).items()}

def fbits(p,n,order=None):
    # Dual total correlation by deleting one site in each conditional entropy.
    H0=H(p.values())
    D=H0
    for i in range(n):
        q=Counter()
        for s,y in p.items():q[s&~(1<<i)]+=y
        D-=H0-H(q.values())
    return H0,D

def make_bounds(p,n,a,rounds=125):
    """Construct a report law, then an admissible dual law using exact rationals."""
    t=-log(a)
    I=sum(x*size(s) for s,x in p.items())
    H0=H(p.values())
    N=1<<n
    scale=1<<37
    # Multiplicative updates propose witnesses only. No optimality assumption.
    q=[1/N]*N
    edges=[(float(x),[(b,float(a**size(s^b))) for b in subsets(s)]) for s,x in p.items()]
    for _ in range(rounds if a<1 else 0):
        vals=[0.]*N
        for x,l in edges:
            den=sum(q[b]*z for b,z in l)
            for b,z in l:vals[b]+=q[b]*z*x/den
        q=vals
    y=[Fr(int(x*scale),scale) for x in q] if a<1 else [Fr(0)]*N
    y[0]+=1-sum(y)
    need(sum(y)==1 and min(y)>=0)
    Z={s:sum(y[b]*a**size(s^b) for b in subsets(s)) for s in p}
    need(min(Z.values())>0)
    U=fsum(-x*log(Z[s]) for s,x in p.items())
    w={s:x*a**size(s)/Z[s] for s,x in p.items()}
    M=max(sum(z for s,z in w.items() if s&b==b)/a**size(b) for b in cube(n))
    need(M>=1 and sum(z*y[b]/a**size(b) for s,z in w.items() for b in subsets(s))==1)
    w={s:z/M for s,z in w.items()}
    for b in cube(n):
        need(sum(z for s,z in w.items() if s&b==b)<=a**size(b))
    L=I*t-fsum(x*log(x/w[s]) for s,x in p.items())
    eq(U-L,log(M))
    # Reconstruct the report law's actual objective with its own marginal.
    joint=Counter()
    marginal=Counter()
    for s,x in p.items():
        for b in subsets(s):
            if y[b]:
                mass=x*y[b]*a**size(s^b)/Z[s]
                marginal[b]+=mass
                joint[s,b]=mass
    need(sum(marginal.values())==1)
    primal=fsum(x*(log(x/p[s]/marginal[b])+t*size(s^b)) for (s,b),x in joint.items())
    eq(primal+fsum(x*log(x/y[b]) for b,x in marginal.items()),U)
    le(L,primal)
    return max(0,L,H0-n*log1p(a)),min(t*I,H0,primal),M
