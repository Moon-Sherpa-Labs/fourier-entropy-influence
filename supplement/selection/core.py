"""Standalone no-dependency validation utilities."""
from math import fsum,log,exp,sqrt,comb,isclose
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product

def need(condition,*context):
    if not condition:
        raise AssertionError(context)

def near(x,y,*tag):
    need(isclose(x,y,rel_tol=8e-10,abs_tol=8e-10),x,y,*tag)

def below(x,y,*tag):
    need(x<=y+8e-10*(1+abs(x)+abs(y)),x,y,*tag)

def eta(x):
    return -float(x)*log(x) if x else 0.

def allsigns(n):
    yield from product((-1,1),repeat=1<<n)

def wt(f):
    a=list(f)
    step=1
    while step<len(a):
        for j in range(0,len(a),step*2):
            for x in range(j,j+step):
                a[x],a[x+step]=a[x]+a[x+step],a[x]-a[x+step]
        step*=2
    return a

@lru_cache(maxsize=4096)
def law(f):
    num=wt(f)
    need(sum(x*x for x in num)==len(f)**2,'parseval')
    return tuple(x*x/len(f)**2 for x in num)

def moments(p):
    return (sum(p),sum(j.bit_count()*x for j,x in enumerate(p)),
            sum(j.bit_count()*(j.bit_count()-1)*x for j,x in enumerate(p)))

def params(kappa):
    return 2+kappa,2*(1+kappa)*log((1+kappa)/kappa)
