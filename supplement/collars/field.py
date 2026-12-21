"""Helpers for the local cost. Each table is a list of real tuples."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'leveled'))
from walklib import *

from types import SimpleNamespace

def diff(a,b):
    return tuple(x-y for x,y in zip(a,b))

def wd(a):
    return dot(a,a)

def mixed(v,mask):
    a=list(v)
    for i in range(mask.bit_length()):
        b=1<<i
        if mask&b:
            for j in range(len(v)):
                if not j&b:
                    x,y=a[j],a[j+b]
                    a[j]=tuple(s+t for s,t in zip(x,y))
                    a[j+b]=diff(x,y)
    return [wd(x) for x in a]

def local(r,mask):
    # Unnormalized output masses. Mask is one site in the table.
    z=sum(r)
    L=A=0.
    for j,q in enumerate(r):
        if j&mask and q:
            m=q+r[j^mask]
            L+=q*log(m/q)/z
            A+=m*binary(q/m)/z
    return L,A

def stats(v):
    N=len(v)
    n=N.bit_length()-1
    a=[wd(t) for t in v]
    W=sum(a)
    need(W>0 and N==1<<n)
    r=vec_weight(v)
    eq(sum(r),N*W)
    HZ=H(r)
    T=n*log(2)-H(a)
    p=[t/(N*W) for t in r]
    I=[fsum(t for j,t in enumerate(p) if (j>>i)&1) for i in range(n)]
    D=fsum(j.bit_count()*(j.bit_count()-1)*t for j,t in enumerate(p))
    l=[0.]*n
    h=[0.]*n
    c=[0.]*n
    for x,y,i in edges(n):
        w=a[x]+a[y]
        q=wd(diff(v[x],v[y]))/2
        c[i]+=q/W
        if q:
            l[i]+=q*log(w/q)/W
            h[i]+=w*binary(q/w)/W
    for b,d in zip(c,I):eq(b,d)
    return SimpleNamespace(N=N,n=n,W=W,p=p,H=HZ,T=T,I=sum(I),D=D,L=sum(l),A=sum(h),l=l,h=h,i=I,Q=HZ-sum(l))

def families():
    rng=Random(25116)
    for n in range(5):
        if n<=3:
            for f in signs(n):yield 'sign',[(x,) for x in f]
        for a in range(24):
            d=1 if a%2 else 3
            v=[tuple(rng.randint(-5,5) if rng.random()<.68 else 0 for i in range(d)) for _ in cube(n)]
            if sum(map(wd,v)):yield ('real' if d==1 else 'vector'),v

def child(v,i,Z):
    bit=1<<i
    a=[x for j,x in enumerate(v) if not j&bit]
    b=[x for j,x in enumerate(v) if j&bit]
    if not Z:return a,b
    return ([tuple(s+t for s,t in zip(x,y)) for x,y in zip(a,b)],
            [diff(x,y) for x,y in zip(a,b)])
