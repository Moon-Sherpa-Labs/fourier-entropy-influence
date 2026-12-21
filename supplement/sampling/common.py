"""Small direct checks. Entropies in nats. No external packages."""
from fractions import Fraction as Fr
from math import log, comb, fsum, prod, sqrt
from itertools import product, combinations
from random import Random
from collections import Counter, defaultdict

def need(ok,*msg):
    if not ok:
        raise AssertionError(msg)

def le(a,b,*msg):
    need(a <= b+3e-10*(1+abs(a)+abs(b)),a,b,*msg)

def eq(a,b,*msg):
    le(a,b,*msg)
    le(b,a,*msg)

def eta(u):
    return -u*log(u) if u else 0.

def phi(z):
    return eta(z*z)

def wht(f):
    w=list(f)
    step=1
    while step<len(w):
        for i in range(len(w)):
            if i&step:
                w[i-step],w[i]=w[i-step]+w[i],w[i-step]-w[i]
        step*=2
    return w

def weights(f):
    return [t*t for t in wht(f)]

def signs(n):
    return product((-1,1),repeat=1<<n)

def H(w):
    t=sum(w)
    return fsum(eta(z/t) for z in w)

def total(w):
    return sum(k.bit_count()*x for k,x in enumerate(w))

def influence(f):
    return sum(f[x]!=f[x^(1<<i)] for x in range(len(f))
               for i in range(len(f).bit_length()-1))

def subsets(x):
    y=x
    while True:
        yield y
        if not y:
            return
        y=(y-1)&x

def pick(x,mask):
    r=0
    position=1
    while mask:
        b=mask&-mask
        if x&b:
            r+=position
        position*=2
        mask^=b
    return r

def cube(n):
    return tuple(range(1<<n))
