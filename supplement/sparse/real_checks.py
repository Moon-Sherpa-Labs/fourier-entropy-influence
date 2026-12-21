"""Physical sign flips and signed derivative rates by direct sparse-mask sums."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'sampling'))
from common import *

from math import log1p,exp
L=log(2)

def xl(x):
    return x*log(abs(x)) if x else 0.

def Phi(z):
    z=abs(z)
    if z>8:
        return 1+fsum(z**(-2*j)/((2*j+1)*(j+1)) for j in range(1,13))
    return z*(xl(z+1)+xl(z-1)-2*xl(z))

def J(r):
    return r*log1p(1/r) if r else 0.

def test(f,R):
    # R are reciprocal square roots of the mask probabilities.
    n=len(R)
    N=len(f)
    M=N-1
    p=wht(f)
    w=[a*a for a in p]
    I=total(w)/N**2
    mu=[Fr(sum(w[s] for s in cube(n) if s>>i&1),N*N) for i in range(n)]
    q=[r**(-2) for r in R]
    t=[-log(z) for z in q]
    g=W=sum(m*z for m,z in zip(mu,t))
    norm=Fr(0)
    mix=0.
    marginal=[Fr(0)]*N
    der=[float(x) for x in mu]
    V=[float(x) for x in mu]
    signed=[0.]*n
    local=[Fr(0)]*n
    for y in cube(n):
        prob=prod(q[i] if y>>i&1 else 1-q[i] for i in range(n))
        a=[Fr(p[s],N)*prod(R[i] for i in range(n) if s>>i&1)
           if s&~y==0 else Fr(0) for s in cube(n)]
        z=wht(a)
        m=sum(x*x for x in a)
        need(m*N==sum(x*x for x in z))
        row=fsum(xl(x*x) for x in z)/N
        for x in cube(n):
            marginal[x]+=prob*z[x]**2
        norm+=prob*m
        g-=prob*row
        W-=prob*xl(m)
        mix+=prob*(row-xl(m))
        for i in range(n):
            j=1<<i
            if not y&j:
                # conditional scalar derivative, with the tested bit absent
                other=prob/(1-q[i])
                b=wht([Fr(p[s+j],N)*prod(R[h] for h in range(n) if s>>h&1)
                       if s&~y==0 else Fr(0) for s in cube(n)])
                signed[i]+=float(other)*fsum(float(v*v)*Phi(float(u/(v*R[i])))
                                    for u,v in zip(z,b) if v)/N
                loc=other*sum(min(v*v,q[i]*u*u) for u,v in zip(z,b))/N
                local[i]+=loc
            # Derivative from raw probability and all Walsh summands.
            score=-1 if y&j else q[i]/(1-q[i])
            dz=[(z[x]-z[x^j])/4 for x in cube(n)]
            drow=fsum(float(2*u*v)*(1+log(u*u)) for u,v in zip(z,dz) if u)/N
            dm=sum(a[s]**2 for s in cube(n) if s&j)
            der[i]-=prob*(score*row+drow)
            V[i]-=prob*(score*xl(m)+(float(dm)*(1+log(m)) if m else 0))
    need(norm==1 and marginal==[1]*N)
    eq(W-g,mix)
    le(0,g)
    le(g,W)
    le(W,H(w))
    le(mix,2*I)
    for i in range(n):
        j=1<<i
        raw=0
        for y in cube(n):
            if not y&j:
                continue
            prob=prod(q[h] if y>>h&1 else 1-q[h] for h in range(n))
            b=[Fr(p[s],N)*prod(R[h] for h in range(n) if s>>h&1)
               if s&~y==0 else Fr(0) for s in cube(n)]
            z=wht(b)
            raw+=prob*sum((abs(z[x])-abs(z[x^j]))**2 for x in cube(n))/(4*N)
        need(raw==local[i],raw,local[i])
        eq(signed[i],der[i])
        le(0,der[i])
        le(der[i],2*mu[i])
        le(0,V[i])
        le(V[i],mu[i])
    return sum(der),sum(V)

def direct(f,t):
    # independent rate evaluation using products, no formula for the endpoint
    n=len(f).bit_length()-1
    q=exp(-t)
    p=wht(f)
    d=0.
    for i in range(n):
        j=1<<i
        for y in subsets(len(f)-1-j):
            X=[z for z in subsets(y)]
            a=wht([p[z]*q**(-z.bit_count()/2) for z in X])
            b=wht([p[z+j]*q**(-z.bit_count()/2) for z in X])
            d+=q**y.bit_count()*(1-q)**(n-1-y.bit_count())*fsum(
                  v*v*Phi(sqrt(q)*u/v) for u,v in zip(a,b) if v)/len(a)
    return d/len(f)**2

if __name__=='__main__':
    rows=pairs=overshot=0
    for n in range(4):
        for f in signs(n):
            for R in ([Fr(2)]*n,[Fr(i+3,i+2) for i in range(n)]):
                a,b=test(f,R)
                rows+=1
                pairs+=n
                overshot+=a>b+1e-8
    print('signed rows',rows,'coordinate derivatives',pairs,'summed rates above unshifted information',overshot)
    f=[-1,1,1,1]
    a,b=test(f,[Fr(2)]*2)
    print('one-exception square, q=1/4, signed and unsigned rates',format(a,'.9f'),format(b,'.9f'))
    need(overshot>0)
    for f in ([1,-1],[-1,1,1,1],[-1]+[1]*7,[1,1,1,-1,-1,1,-1,1]):
        val=fsum(direct(f,(i+.5)*.005) for i in range(6400))*.005
        need(abs(val-H(weights(f)))<.0001, f, val,H(weights(f)))
        print('numerical integral on [0,32]',format(val,'.7f'),'entropy',format(H(weights(f)),'.7f'))
    print('PASS. Exact normalizations and modulus energies. Numerical derivatives, entropies and integrals.')
