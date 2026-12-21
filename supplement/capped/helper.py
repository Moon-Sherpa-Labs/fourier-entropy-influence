"""Small sequential local tests. Integer transforms. Counts in bits, penalty values in nats."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'sampling'))
from common import *
from math import exp, log1p, log2, e, ceil
l=log(2)
def hb(ps):
    return fsum(eta(float(p)) for p in ps)/l
def bit(p):
    return hb((p,1-p))
def moment(d,fn):
    return fsum(v*fn(a) for a,v in d.items())
def marginal(d,fn):
    ans=Counter()
    for k,w in d.items():
        ans[fn(k)]+=w
    return ans
def info(d,fn,gn):
    eq(float(sum(d.values())),1)
    a,b,c=(marginal(d,f) for f in (fn,gn,lambda k:(fn(k),gn(k))))
    return hb(a.values())+hb(b.values())-hb(c.values())
def cap(x,T):
    gap=max(0,min(1,x-T))
    return min(x,T)+gap*(1-.5*gap)
def inv(x,a):
    lo,hi=0.,x/(a+1)
    for _ in range(55):
        y=(lo+hi)/2
        if y*(a+log(e+y))<x:lo=y
        else:hi=y
    return (lo+hi)/2
def rad(T):
    lo,hi=1,T+2
    for _ in range(60):
        r=(lo+hi)/2
        if 2*r*log(r)<T+1:lo=r
        else:hi=r
    return (lo+hi)/2
def law(A,n):
    w=weights([int(x in A) for x in cube(n)])
    return {s:Fr(t,len(A)<<n) for s,t in enumerate(w) if t}
def budget(A,n):
    b=n-log2(len(A))
    edges=sum((x^(1<<i)) not in A for x in A for i in range(n))
    return b,edges/len(A)-b
def allsets(n):
    for i in range(1,1<<(1<<n)):
        yield {x for x in cube(n) if i>>x&1}
def samples(n,rng,count):
    for j in range(count):
        d=rng.random()
        yield {x for x in cube(n) if rng.random()<d} or {rng.randrange(1<<n)}
def masks(F,V,den):
    z=0
    for i in range(V.bit_length()):
        t=1<<i
        if V&t:
            a=sum(bool(x&t) for x in F)
            if den*min(a,len(F)-a)<=len(F):z|=t
    return z
def fibers(A,V):
    F=defaultdict(set)
    for x in sorted(A):
        F[x&~V].add(x&V)
    return F
def defects(F,V):
    return fsum(bit(sum(bool(z&(1<<i)) for z in F)/len(F))-
                sum((z^(1<<i)) in F for z in F)/len(F)
                for i in range(V.bit_length()) if V>>i&1)
def split_cost(A,n,U):
    return sum(len(F)*defects(F,W)/len(A) for W in (U,(1<<n)-1-U)
               for F in fibers(A,W).values())
def pieces(A,seq):
    Z=set(A)
    ans=[]
    for F,y in seq:
        B={x for x in Z if x&F==y}
        if B:
            ans.append((F,B))
            Z-=B
        if not Z:break
    need(not Z)
    return ans
def projected(B,F,n):
    W=(1<<n)-1-F
    return {pick(x,W) for x in B}
