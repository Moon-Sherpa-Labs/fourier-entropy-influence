"""Local cube helpers in bits. No search screens used."""
from math import fsum,log,log2,sqrt,comb,exp,atanh
from itertools import product,combinations
from random import Random
from fractions import Fraction as Q
from collections import Counter
from functools import lru_cache

c=1/log(2)
def need(ok,*msg):
    if not ok:raise ArithmeticError(msg)
def near(x,y,*msg):
    need(abs(x-y)<=1.e-9*(1+abs(x)+abs(y)),x,y,*msg)
def below(x,y,*msg):
    need(x<=y+1.e-9*(1+abs(x)+abs(y)),x,y,*msg)
def eta(u):
    return -u*log2(u) if u>0 else 0.
def binary(u):
    return eta(u)+eta(1-u)
def H(a):
    t=sum(a)
    return fsum(eta(z/t) for z in a if z) if t else 0.
def walsh(x):
    a=list(x)
    N=len(a)
    n=N.bit_length()-1
    need(1<<n==N)
    for i in range(n):
        j=1<<i
        for t in range(N):
            if not t&j:a[t],a[t+j]=a[t]+a[t+j],a[t]-a[t+j]
    return a
def badbits(f):
    n=len(f).bit_length()-1
    return [sum(t and not f[x^(1<<j)] for x,t in enumerate(f))
            for j in range(n)]
def active(f):
    n=len(f).bit_length()-1
    return [sum(a!=f[i^(1<<j)] for i,a in enumerate(f)) for j in range(n)]
def all_masks(s):
    t=s
    while True:
        yield t
        if not t:break
        t=(t-1)&s
def slices(f,j):
    b=1<<j
    return (tuple(f[x] for x in range(len(f)) if not x&b),
            tuple(f[x] for x in range(len(f)) if x&b))
def table(n,m):
    return tuple(m>>i&1 for i in range(1<<n))
