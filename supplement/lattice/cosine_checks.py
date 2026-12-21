"""Conditional event, direct extension, and larger radial data sets."""
from helper import *
l=log(2)
def prices(mu,W,J,Hq,X,k,n):
    if W==0:
        eq(Hq,0)
        return
    w=W/mu
    R=Hq/(w+k)
    L=log(n)
    le(Hq,w*(2*X+2*log(J/W)+16))
    le(Hq,1+w*(2+L-X))
    le(Hq,w*log(e*n/w))
    le(W,J)
    le(J,(1<<k)*W)
    le(R,2/3*(L+log(J/W))+20/3)
    le(W/J,exp(10+L-1.5*R))
    le(k*R,exp(L-R))

def extend(z,k):
    n=len(z)-1
    Q=1<<k
    g=[z[x.bit_count()] for x in cube(n)]
    need(all(abs(a)<=Q and (a+Q)%2==0 for a in g))
    f=[(-1)**y.bit_count()*(1 if 2*y<Q+a else -1)
       for a in g for y in cube(k)]
    w=wht(f)
    v=wht(g)
    need(w[Q-1::Q]==v)
    need(sum(f[x]!=f[x^(Q<<j)] for x in range(len(f))
             for j in range(n))==edge(g)[1]//2)
    need(influence(f)*len(f)==total([a*a for a in w]))
    mu,W,J,Hq,_,_,X,vals=radial(z,Q)
    need([vals[x.bit_count()] for x in cube(n)]==v)
    if mu:
        eq(Hq,H([t*t for t in w[Q-1::Q]]))
        prices(mu,W,J,Hq,X,k,n)
        le(mu*Hq,H([t*t for t in w]))
    return mu>0

if __name__=='__main__':
    runs=positive=0
    for n,k in [(1,1),(2,1),(3,1),(4,1),(2,2),(3,2),(2,3)]:
        Q=1<<k
        for z in product(range(-Q,Q+1,2),repeat=n+1):
            runs+=1
            positive+=extend(z,k)
    print('Direct nested signs on all grids for 7 listed shapes',runs,'positive events',positive)
    print('Numerical cosine grid, exact integer Walsh and variation on rounded profile.')
    print('n k mu w R W/J H(q)-n*h(t) target')
    for n in [4,6,8,16,32,64,128,256,512,1024]:
        L=log(n)
        k=ceil((L/2+3*log(L))/l)
        Q=1<<k
        d0=L*L/(2*l)
        t=d0/n
        b=asin(sqrt(t))
        g=[cos(pi/4+b*(n-2*r)) for r in range(n+1)]
        z=[2*round(v*Q/2) for v in g]
        need(all(abs(v)<=Q for v in z))
        le(max(abs(a-u/Q) for a,u in zip(g,z)),1/Q)
        mu,W,J,Hq,_,_,X,vals=radial(z,Q)
        w=W/mu
        prices(mu,W,J,Hq,X,k,n)
        if n<=8:
            need(extend(z,k))
        le(abs(sqrt(W)-sqrt(d0/2)),sqrt(n)/Q)
        le(n*sqrt(t)/2-n/Q,J)
        le(J,n*sqrt(t)+n/Q)
        le(abs(mu-.5),2/Q)
        # Q(S) = Bernoulli(t) product. Check the exceptional-mass bound.
        delta=n**(-1/8)
        bad=0
        for j,num in enumerate(vals):
            a=.5*(j*log(t)+(n-j)*log1p(-t))
            v=exp(a)/sqrt(2)
            u=num/(Q<<n)
            if abs(u-(1 if j%4 in (0,3) else -1)*v)>delta*v:
                bad+=exp(2*a+log(comb(n,j)))
        le(bad,2/(Q*delta)**2)
        gap=Hq-n*(eta(t)+eta(1-t))
        print(n,k,*(f'{v:.7f}' for v in (mu,w,Hq/(k+w),W/J,gap,L-2*log(L)+log(2*l))))
    print('Finite diagnostics. R includes all k controls. No inference from the rate at these sizes.')
