"""Local test helpers. Integer transforms and moments, numerical entropy."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'sampling'))
from common import *
from math import exp, log1p, e, ceil, asin, sin, cos, pi, floor

def edge(f):
    # Sum of squared and absolute differences over ordered edges.
    n=len(f).bit_length()-1
    s=t=0
    for i in range(n):
        for x,a in enumerate(f):
            d=abs(a-f[x^(1<<i)])
            s+=d*d
            t+=d
    return s,t

def radial(z,den=1):
    n=len(z)-1
    N=1<<n
    norm=(N*den)**2
    # sum z_r [t^r](1+t)^(n-d)(1-t)^d
    vals=[]
    for d in range(n+1):
        a,b,t=0,1,0
        for j,r in enumerate(z):
            t+=r*b
            if j<n:
                a,(b,c)=b,divmod((n-2*d)*b-(n+1-j)*a,j+1)
                need(c==0,n,d,j)
        vals.append(t)
    mult=[comb(n,j) for j in range(n+1)]
    mass=[m*t*t for m,t in zip(mult,vals)]
    v=sum(mass)
    W=sum(j*r for j,r in enumerate(mass))
    need(v==N*sum(m*u*u for m,u in zip(mult,z)))
    jump=[abs(a-b) for a,b in zip(z,z[1:])]
    ss=n*sum(comb(n-1,j)*t*t for j,t in enumerate(jump))
    tt=n*sum(comb(n-1,j)*t for j,t in enumerate(jump))
    need(2*W==N*ss)
    if n<=10:
        w=wht([z[x.bit_count()] for x in cube(n)])
        need(all(t==vals[s.bit_count()] for s,t in enumerate(w)))
    J=tt/(N*den)
    Hq=fsum(r/v*(log(v)-2*log(abs(t))) for r,t in zip(mass,vals) if r)
    T=fsum(r/norm*(log(norm)-2*log(abs(t))) for r,t in zip(mass,vals) if r)
    Tp=fsum(r/norm*(log(norm)-2*log(abs(t))) for r,t in zip(mass[1:],vals[1:]) if r)
    X=fsum(j*r/W*log(j) for j,r in enumerate(mass) if j and r)
    mu=v/norm
    eq(T,mu*Hq+eta(mu))
    eq(T,Tp+eta(mass[0]/norm))
    return mu,W/norm,J,Hq,T,Tp,X,vals
