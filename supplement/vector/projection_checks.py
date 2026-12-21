"""Exact moment tests and numerical entropy illustrations for the projection chain."""
# This record checks tensor formulas. Separate exact tests of the 9/8 angular
# multiplier and the rejected edge count are in ../reconciliation/trace_checks.py.
from fractions import Fraction as F
from itertools import product
from math import comb, log2, factorial, acos, pi, asin, fsum
from coarsen import walsh,need

def correlation_spectra(K,l):
    N=len(K)
    R=[sum(K[x][x^z]**l for x in range(N))/N**2 for z in range(N)]
    return walsh(R)

def component_spectra(v,l):
    N=len(v)
    q=[F(0)]*N
    for I in product(range(len(v[0])),repeat=l):
        row=[F(1)]*N
        for i in I:
            row=[b*x[i] for b,x in zip(row,v)]
        q=[b+(a/N)**2 for b,a in zip(q,walsh(row))]
    return q

def gaussian_even(k):
    if k%2: return 0
    return factorial(k)//(2**(k//2)*factorial(k//2))

def multiply(a,b):
    c={}
    for (i,j),v in a.items():
        for (r,s),u in b.items():
            c[i+r,j+s]=c.get((i+r,j+s),0)+v*u
    return c

def moment(p):
    return sum(z*gaussian_even(i)*gaussian_even(j) for (i,j),z in p.items())

def hermite(x,y,l):
    # Probabilists' Hermite polynomial, before normalization by sqrt(l!).
    p={}
    for a in range(1+l//2):
        r=l-2*a
        m=F((-1)**a*factorial(l),2**a*factorial(a)*factorial(r))
        for i in range(r+1):
            p[i,r-i]=m*comb(r,i)*x**i*y**(r-i)
    return p

def Hval(q):
    return fsum(-float(x)*log2(float(x)) for x in q if x)

def orthogonal(m):
    # For two orthogonal labels the tensor makes all 2^m input directions orthogonal.
    N=2**m
    freq=[(2*t-N)**2 for t in range(N+1)]
    norm=2**N
    need(sum(comb(N,t)*v for t,v in enumerate(freq))==N*norm,'E sign Fourier square')
    need(sum(comb(N,t)*v*v for t,v in enumerate(freq))==(3*N*N-2*N)*norm,'E fourth power')
    eh=fsum((comb(N,t)/norm)*(v/N)*log2(N*N/v) for t,v in enumerate(freq) if v)
    need(-1e-10<=m-eh<=log2(3)+1e-10,'mixture bound')
    if m==1:
        need(eh==0,'strict finite Jensen gap')
    return round(eh,8)

def main():
    v=[(F(1),F(0)),(F(0),F(1)),(F(3,5),F(4,5)),(F(-1),F(0))]
    K=[[x[0]*y[0]+x[1]*y[1] for y in v] for x in v]
    for l in (1,2,3,5,7):
        q=correlation_spectra(K,l)
        need(q==component_spectra(v,l) and min(q)>=0 and sum(q)==1,'law')
        need(sum(t.bit_count()*p for t,p in enumerate(q))==
             sum(1-K[x][x^b]**l for x in range(4) for b in [1,2])/8,'quadratic energy')
        poles=[hermite(x,y,l) for x,y in v]
        for s in range(4):
            p={}
            for i,a in enumerate(poles):
                for pair,w in a.items():
                    p[pair]=p.get(pair,F(0))+(-1)**((i&s).bit_count())*w/4
            sq=multiply(p,p)
            need(moment(sq)==factorial(l)*q[s],'Gaussian second moment')
            need(moment(multiply(sq,sq))<=9**l*moment(sq)**2,'Gaussian fourth moment')
        print('l',l,'exact q',list(map(str,q)),'entropy',round(Hval(q),8))
    for l in (1,3,5):
        kk=[[K[x//4][y//4]*K[x%4][y%4] for y in range(16)] for x in range(16)]
        q=correlation_spectra(K,l)
        need(correlation_spectra(kk,l)==[a*b for a in q for b in q],'tensor product')
    angles=sum(acos(float(K[x][x^b])) for x in range(4) for b in (1,2))/(4*pi)
    equiv=sum(1-2*asin(float(K[x][x^b]))/pi for x in range(4) for b in (1,2))/8
    need(abs(equiv-angles)<1e-12,'angles')
    for m in (1,2,3,4,6,8,10):
        print('m',m,'orthogonal mean law entropy',m,'average sign entropy',orthogonal(m))
    print('PASS. Exact tensor and Gaussian polynomial checks. Entropies use floating point.')

if __name__=='__main__':
    main()
