"""Common small-cube routines, single process, no network."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'forcing'))
from common30 import *
from math import prod, atanh
from fractions import Fraction as Q

def lq(a):
    return log1p(float(a-1)) if a>Q(1,2) and a<2 else log(a)

def phi31(b):
    return -float(b*b)*2*lq(abs(b)) if b else 0.

def ent31(p):
    return fsum(-float(a)*lq(a) for a in p if a)

def tab(f,x):
    b=list(map(Q,f))
    u=[Q(1)]*len(b)
    for j,t in enumerate(x):
        z=1<<j
        for a in range(len(b)):
            if a&z:continue
            l,r=b[a],b[a+z]
            b[a]=(l+r+t*(l-r))/2
            b[a+z]=(l-r)/2
            u[a+z]=u[a]*(1-t*t)
    p=[t*t*v for t,v in zip(b,u)]
    return b,u,p

def raw31(f,x):
    b,u,p=tab(f,x)
    return (fsum(float(v)*phi31(t) for v,t in zip(u,b)),
            sum(s.bit_count()*v for s,v in enumerate(p)))

def p_at(z,x):
    return prod((1+(-1 if z>>i&1 else 1)*v)/2 for i,v in enumerate(x))

def direct31(f,x):
    n=len(x)
    N=1<<n
    hat=wht(f)
    b=[sum(Q(hat[v],N)*prod(t for j,t in enumerate(x) if (v^s)>>j&1)
           for v in cube(n) if v&s==s) for s in cube(n)]
    u=[prod(1-t*t for i,t in enumerate(x) if s>>i&1) for s in cube(n)]
    p=[v*w*w for v,w in zip(u,b)]
    pi=[sum(p_at(z,x) for z in cube(n) if f[z]!=f[z^(1<<i)]) for i in range(n)]
    return b,u,p,pi

def biases(n):
    return tuple(Q((-1)**j,3**(2**j)) for j in range(n))

def examples31():
    for n in range(4):
        for f in signs(n):
            yield f, biases(n)
    gen=Random(31917)
    for n in (4,5):
        for _ in range(13):
            yield tuple(gen.choice((1,-1)) for j in cube(n)),biases(n)

def omega(r):
    r=abs(float(r))
    if r==0:return 0.
    def A(v):
        return v*v*(log(v)/2-.25) if v else 0.
    def B(v):
        return v**3*(log(v*v)-2/3)/3 if v else 0.
    return 1.5*((A((r+1)**2)-A((r-1)**2))/(4*r)-
                (B(r+1)-B(r-1))/2)-1/3

def gamma(r):
    r=abs(r)
    if r==0:return 0.
    if r==1:return 1.5
    if r>1:return r*r*gamma(1/r)
    return .75*(1+r*r-(1-r*r)**2*atanh(r)/r)

def regular31():
    for f,x in examples31():
        yield f,tuple(Q((-1)**j,(len(f)+1)**(1<<j)) for j in range(len(x)))
