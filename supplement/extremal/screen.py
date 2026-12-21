"""Exact entropy and combinatorial screens for small ratio maximizers."""
from functools import lru_cache
from itertools import combinations
from math import comb, gcd, log2
from skew_checks import need, walsh

@lru_cache(None)
def maxedges(n,k):
    if n==0:
        need(k in (0,1),'singleton')
        return 0
    return max(maxedges(n-1,a)+maxedges(n-1,b)+a for a in range(max(0,k-2**(n-1)),k//2+1) for b in [k-a])

@lru_cache(None)
def children(n,k,r):
    top=maxedges(n,k)
    pairs=[]
    for a in range(max(0,k-(1<<(n-1))),k//2+1):
        b=k-a
        budget=maxedges(n-1,a)+maxedges(n-1,b)+a-top+r
        if budget>=0:
            pairs.append((a,b,budget))
    return pairs

def powers(terms):
    # log linear form with integer coefficients, comparing its sign via integer powers.
    values={}
    for x,e in terms:
        if e==0:continue
        need(x>0,'log argument')
        values[x]=values.get(x,0)+e
    unit=0
    for c in values.values():unit=gcd(unit,c)
    if unit==0:return 0
    a=b=1
    for x,c in values.items():
        if c>0:a*=x**(c//unit)
        if c<0:b*=x**(-c//unit)
    return int(a>b)-int(a<b)

def hmass(z,t):
    # t h_2(z/t), 0<=z<=t integers.
    need(0<=z<=t,'entropy argument')
    return [(t,t),(z,-z),(t-z,z-t)]

def entropy_test(n,k,r):
    # Scale all probabilities by N^2. The minority has M internal edges.
    N=1<<n
    p=4*k*(N-k)
    I=2*N*(n*k-2*(maxedges(n,k)-r))
    # one-point flip H * N^2 and I * N^2
    p0=4*(N-1)
    h0=hmass(p0,N*N)+[(N-1,p0)]
    I0=2*N*n
    # H <= h(eps)+eps*n*h(I/(eps*n)) for a nonempty Fourier label
    cap=hmass(p,N*N)+hmass(I,n*p)
    return powers([(s,t*I0) for s,t in cap]+[(s,-t*I) for s,t in h0])

def candidates(n):
    for k in range(1,(1<<n)//2+1):
        r=0
        while r<=maxedges(n,k) and entropy_test(n,k,r)>=0:
            r+=1
        if r:yield k,r-1

@lru_cache(None)
def family(n,k,r):
    # All sets with exactly maxedges(n,k) - r internal edges.
    if r<0 or r>maxedges(n,k):return ()
    if n==0:return (k,)
    z=1<<(n-1)
    if k>z:
        return tuple(((1<<(2*z))-1)^s for s in family(n,2*z-k,r))
    out=[]
    for a,b,budget in children(n,k,r):
        for i in range(budget+1):
            one=family(n-1,a,i)
            if not one:continue
            for j in range(budget-i+1):
                two=family(n-1,b,j)
                common=a-(budget-i-j)
                if common<0: continue
                for x in one:
                    for y in two:
                        if (x&y).bit_count()!=common:continue
                        out.append(x|(y<<z))
                        if a!=b:out.append(y|(x<<z))
    return tuple(out)

if __name__=='__main__':
    for n in (2,3,4,5,6):
        print('candidate sizes and budgets',n,list(candidates(n)),flush=True)
    for r in range(4):
        print('family sizes at n=5, exact deficit',r,[len(family(5,k,r)) for k in range(17)],flush=True)
