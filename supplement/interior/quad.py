"""Small deterministic quadrature, double precision."""
from common31 import *
from math import cos, pi

def rule(n):
    out=[]
    for j in range(1,n+1):
        x=cos(pi*(j-.25)/(n+.5))
        for _ in range(60):
            p,h=1.,x
            for k in range(2,n+1):
                p,h=h,((2*k-1)*x*h-(k-1)*p)/k
            dp=n*(x*h-p)/(x*x-1)
            dx=h/dp
            x-=dx
            if abs(dx)<1e-15:break
        need(abs(dx)<1e-14)
        out.append((x,2/((1-x*x)*dp*dp)))
    eq(fsum(w for x,w in out),2)
    return out

def intervals(nodes,*limits):
    for a,b in zip(limits,limits[1:]):
        for t,w in nodes:
            s=(t+1)/2
            h=(s*s*(3-2*s))
            yield a+(b-a)*h, (b-a)*3*w*s*(1-s)

def smooth(r):
    r=abs(float(r))
    if r<1e-4:return r*r*(1-r*r/10)
    if r<=2:return omega(r)
    # for r>2, integrate Omega'=Gamma/r from infinity using the convergent series of Gamma
    ans=2*log(r)+2/3
    for k in range(2,26):
        ans+=6*r**(-2*(k-1))/((2*k+1)*(2*k-1)*(2*k-3)*(2*k-2))
    return ans

def GM(r):
    r=abs(float(r))
    if r>1:return r*r*GM(1/r)
    if r<1e-4:return 2*r*r-.4*r**4
    return gamma(r)
