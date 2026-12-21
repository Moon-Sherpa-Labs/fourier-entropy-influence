"""Numerical dephasing, trace comparison and finite projection checks."""
from field import *

def price(n,y,k):
    M=1<<n
    B=diag(M,[0.]*M)
    for (x,z,i),a in zip(edges(n),y,strict=True):
        c=(a+k-1)/2
        for h,j in [(x,z),(z,x)]:
            B[h][h]+=exp(-a)+c
            B[h][j]-=c
    return B

def dephase(A,i):
    return [[a if not ((x^y)&(1<<i)) else 0. for y,a in enumerate(row)] for x,row in enumerate(A)]

def S(A):
    d,V=eigen(A)
    le(0,min(d))
    return fsum(eta(max(0.,x)) for x in d if x>1e-13)

def tr(A,B):
    return sum(dot(x,y) for x,y in zip(A,B))

def checks(v,rng):
    a=stats(v)
    rho=[[u/a.W for u in row] for row in gram(v)]
    ev=S(rho)
    le(ev+a.T,a.A)
    state=rho
    e0=ev
    for i in range(a.n):
        state=dephase(state,i)
        e=S(state)
        le(log(2)-a.h[i],e-e0)
        e0=e
    eq(e0,a.n*log(2)-a.T)
    for k in [1.,3.]:
        y=[rng.choice((0.,.03,.4,1.,3.,8.)) for e in edges(a.n)]
        B=price(a.n,y,k)
        lam,_=eigen(B)
        le(fsum(exp(-x) for x in lam),1.)
        cost=tr(B,rho)
        le(a.L+k*a.I,cost)
        comp=0.
        for (x,z,i),t in zip(edges(a.n),y,strict=True):
            m=(wd(v[x])+wd(v[z]))/a.W
            q=wd(diff(v[x],v[z]))/(2*a.W)
            comp+=m*exp(-t)+q*(t+k-1)
        eq(comp,cost)
    # Rademacher law in the output space, verifying the same first and fourth moment estimates.
    lg=hh=ig=0.
    d=len(v[0])
    for eta0 in product((-1,1),repeat=d):
        w=[(dot(z,eta0),) for z in v]
        if not any(map(wd,w)):continue
        b=stats(w)
        c=b.W/(a.W*2**d)
        lg+=c*b.L
        ig+=c*b.I
        hh+=c*b.H
    le(lg,a.L)
    eq(ig,a.I)
    le(a.H-log(3),hh)
    return a.n

def tensor(u,v):
    return [tuple(a*b for a in x for b in y) for x in u for y in v]

def main():
    rng=Random(25467)
    seen=deph=0
    fields=[]
    for kind,v in families():
        deph+=checks(v,rng)
        seen+=1
        if kind!='sign' and len(v)<=8:fields.append(v)
    print('Matrices',seen,'dephasing steps',deph,'trace tests',2*seen,'finite projection laws',seen)
    for j in range(50):
        v,w=rng.choices(fields,k=2)
        a,b,c=stats(v),stats(w),stats(tensor(v,w))
        for key in ('H','L','I','T','A'):
            eq(getattr(a,key)+getattr(b,key),getattr(c,key))
    print('Tensor comparisons',50)
    f=[(-1,),(1,),(1,),(1,)]
    y=[2*int(f[x]==f[z]) for x,z,i in edges(2)]
    B=price(2,y,1)
    val=tr(B,gram(f))/4
    eq(val,1+exp(-2))
    need(val<stats(f).H)
    trace=sum(exp(-x) for x in eigen(B)[0])
    need(trace<1)
    print('Two-bit failure at k=1, trace, cost, H_Z',*[round(t,9) for t in (trace,val,stats(f).H)])
if __name__=='__main__':
    main()
