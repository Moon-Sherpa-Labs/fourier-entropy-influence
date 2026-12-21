"""Odd faces, repeated parity, the endpoint and numerical integrals."""
from process import *

def explicit(n):
    c=[(-1)**(x.bit_count()*(x.bit_count()-1)//2) for x in cube(n)]
    for x in cube(n):
        for i,j in combinations(range(n),2):
            a,b=1<<i,1<<j
            need(c[x]*c[x^a]*c[x^b]*c[x^a^b]==-1)
    v=[(z,) for z in c]
    h=stats(v)
    eq(h.L,0)
    eq(h.I,n/2)
    for i in range(n):
        b=child(v,i,True)[1]
        e=stats(b)
        need(2*e.W==4*e.N)
        eq(h.i[i],.5)
        eq(e.L,(n-1)*log(2)/2)
        for x,y,j in edges(n-1):
            need(sorted([wd(b[x]),wd(b[y])])==[0,4])
    # F=L on 1+b parity, and the starting price k for one exceptional vertex.
    for d in (1,4,16):
        v=[(d+(-1)**x.bit_count(),) for x in cube(n)]
        h=stats(v)
        eq(h.L*(1+d*d),n*log(1+d*d))
        eq(h.I*(1+d*d),n)
        hs,ts=ent_grad(v)
        b=1/d
        rho=b*((1+b)*logs((1+b)**2)-(1-b)*logs((1-b)**2))/2-b*b*log(b*b)
        eq((hs+ts)/h.I,rho/(b*b))
    e=stats([(-1 if x==0 else 1,) for x in cube(n)])
    eq(fsum(eta(p) for p in e.i)/e.I,(n-1)*log(2))

def rates(v,a,b):
    j=l=g=0.
    for R,c in flow(v,a,b):
        if not c:continue
        scale=float(c.prob/c.r)
        j+=scale*c.j
        l+=scale*c.e.L
        g+=scale*c.B
    return j,l,g

def area(v,steps):
    # r=t^4 for a midpoint sum. The Jacobian for reversed q is 4t^3.
    h=stats(v)
    J=L=B=0.
    for i in range(steps):
        a,b=2*i+1,2*steps
        j,l,g=rates(v,a*a,b*b)
        weight=4*(a/b)**3/steps
        J+=j*weight
        L+=l*weight
        B+=g*weight
    err=max(abs(J-h.H),abs(L+B-h.H-h.T))
    need(err<.0002,err,h)
    return err

def main():
    for n in range(2,10):explicit(n)
    print('Odd faces, derivative fields, parity and rare one-point test n=2..9.')
    v=[(-1,),(1,),(1,),(1,)]
    for b in [2,8,32,128,512,2048]:
        j,l,g=rates(v,1,b)
        eq(j,log(1+b*b))
        print('denominator, j-log(1/r), l-log(1/r)',b,round(j-2*log(b),8),round(l-2*log(b),8))
    cases=[v,[(1,)]*7+[(-1,)],[(1,0),(0,0),(-2,1),(1,4)],[(3,),(2,),(1,),(-2,)]]
    for steps in [96,192]:
        print('Numerical midpoint integrals, panels, worst absolute residual',steps,
              '%.6g'%max(area(z,steps) for z in cases))

if __name__=='__main__':main()
