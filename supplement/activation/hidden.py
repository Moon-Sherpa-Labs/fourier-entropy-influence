"""Exact finite checks for the hidden-selector obstruction. No external packages."""
from math import comb
from fractions import Fraction as F
from itertools import product

def need(x,message):
    if not x:
        raise ArithmeticError(message)

def distribution(r):
    n=2**r
    def pmf(b):
        return [comb(n,t)*b**t*(n-b)**(n-t) for t in range(n+1)]
    denom=n**n
    total=[(n-1)*2*n*u for u in pmf(r)]
    for b in range(2*n):
        row=pmf(min(b,n))
        need(sum(row)==denom and row[min(b,n)]==max(row),'conditional mode')
        for t,u in enumerate(row):
            total[t]+=u
    norm=2*n*n*denom
    need(sum(total)==norm,'whole law')
    need(min(total)*4*n**3>=norm,'pointwise floor')
    need(total[-1]*2*n>=norm,'synchronization')
    mu=F(sum(t*u for t,u in enumerate(total)),norm*n)
    need(mu<=F(r+1,n),'gate cost')
    return total,norm

def best_degree(r,weights,norm,cutoff):
    # Monic orthogonal polynomials on the entire integer grid.
    # Normalize all weights only at the last step.
    n=2**r
    b=[1]*(n+1)
    prev=[0]*(n+1)
    last=1
    sse=F(1)
    for degree in range(cutoff+1):
        sq=[w*t*t for w,t in zip(weights,b)]
        h=sum(sq)
        v=sum((-1)**i*w*t for i,(w,t) in enumerate(zip(weights,b)))
        need(h>0,'positive norm')
        sse-=F(v*v,h*norm)
        need(0<=sse<=1,'Parseval')
        if sse<=F(1,64):
            return degree
        a=F(sum(i*t for i,t in enumerate(sq)),h)
        prev,b=b,[(i-a)*x-F(h,last)*y for i,(x,y) in enumerate(zip(b,prev))]
        last=h
    return None

def finite_difference(p):
    return sum((-1)**(len(p)-1-t)*comb(len(p)-1,t)*v for t,v in enumerate(p))

def coefficient_test():
    for n in [2,5,9,15]:
        p=[3*t**4-7*t**2+9*t+8 for t in range(n+1)]
        for s in range(n+1):
            coeff=sum(comb(n,t)*p[t]*(-1)**(s-t)*comb(n-t,s-t) for t in range(s+1))
            need(coeff==comb(n,s)*finite_difference(p[:s+1]),'Bernstein identity')
            if s>4:
                need(coeff==0,'degree')
    print('Bernstein coefficients and degrees checked exactly.')

def small_construction():
    # Direct enumeration on r=2 with 13 total input bits.
    r=2
    n=1<<r
    weights,norm=distribution(r)
    counts=[0]*(n+1)
    tab=[]
    for c in range(n):
        for b in range(2*n):
            for Y in product(range(n),repeat=n):
                t=r if c!=n-1 else min(b,n)
                j=sum(y<t for y in Y)
                counts[j]+=1
                tab.append((-1)**j)
    need(all(c*norm==w*len(tab) for c,w in zip(counts,weights)),'explicit law')
    total=sum(tab[x]!=tab[x^(1<<i)] for x in range(len(tab)) for i in range(13))
    print('r=2 full enumeration of',len(tab),'input signs, I =',F(total,len(tab)))

def main():
    coefficient_test()
    small_construction()
    for r in [2,4,5,6]:
        W,D=distribution(r)
        cutoff=min(18,1<<r)
        result=best_degree(r,W,D,cutoff)
        print('Small diagnostic r',r,'N',2**r,'least degree for squared error <=1/64',
              str(result) if result is not None else '>'+str(cutoff))
    for r in [16,32,64,128,256]:
        n=2**r
        s=2*r
        # Exact consecutive ratios, no approximation to huge binomial factorials.
        for t in range(s):
            need((n-t)*r-(n-r)*(s-t)==(n-s)*(t-r),'minimum of ratio')
        need((r+1)*72<=n,'joint moment inequality hypothesis')
        b=r-(r.bit_length()-1)
        ilo=F(2*(n-1)*r*b,n)
        need(ilo>=F(r*r,2) and (3*r+1)*(r+1)<=8*ilo,'influence and gate cost')
        need(s-1-(1+F(3*r,2))>=F(r,4),'complex growth exponent')
        # ln 2 > 2/3 by integrating the tangent line to 1/x at x=3/2.
        hup=4*r+2+8*r*(b-1)+6*r+r
        need(hup<=17*ilo,'conditioned entropy bound')
        print('Exact constants checked at r',r,'log2 N',r)
    print("PASS. Small degree checks are diagnostics. The all-degree growth argument is analytical.")

if __name__=='__main__':
    main()
