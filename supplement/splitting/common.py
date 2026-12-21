"""Small standalone cube utilities. Integer transforms, no third-party packages."""
from functools import lru_cache
from math import log, log2, fsum, isclose

def need(value,*where):
    if not value:
        raise AssertionError(where)

def equal(a,b,*where):
    need(isclose(a,b,rel_tol=3e-11,abs_tol=2e-11),a,b,*where)

def eta(x):
    return -x*log(x) if x else 0.

def entropy(p):
    return fsum(map(eta,p))

def walsh(f):
    a=list(f)
    N=len(a)
    step=1
    while step<N:
        for i in range(0,N,step*2):
            for j in range(i,i+step):
                a[j],a[j+step]=a[j]+a[j+step],a[j]-a[j+step]
        step*=2
    return tuple(a)

@lru_cache(maxsize=4096)
def law(f):
    N=len(f)
    a=walsh(f)
    need(sum(x*x for x in a)==N*N)
    return tuple(x*x/(N*N) for x in a)

@lru_cache(None)
def low(n,i):
    return tuple(x for x in range(1<<n) if not x & (1<<i))

@lru_cache(maxsize=4096)
def children(f):
    n=len(f).bit_length()-1
    return tuple(tuple(tuple(f[x+(b<<i)] for x in low(n,i))
                       for b in range(2)) for i in range(n))

def signs(n):
    N=1<<n
    for code in range(1<<N):
        yield tuple(1-2*((code>>x)&1) for x in range(N))

def harmonic(d):
    return fsum(1/k for k in range(1,d+1))
