"""Small-cube integer flow with source and sink. All cube edges are unordered."""
from collections import deque
from fractions import Fraction as Q
from itertools import product
from math import fsum,log,exp,sqrt,comb,isclose
from random import Random

def need(x,*rest):
    if not x:raise AssertionError(rest)
def near(x,y,*rest):
    need(isclose(float(x),float(y),abs_tol=2.e-10,rel_tol=2.e-10),x,y,rest)
def below(x,y,*rest):
    need(x<=y+2.e-10*(1+abs(x)+abs(y)),x,y,rest)
def edges(N):
    n=N.bit_length()-1
    need(N==1<<n)
    return [(x,x^(1<<i)) for i in range(n) for x in range(N) if not x>>i&1]
def flips(f):
    N=len(f)
    return Q(2*sum(f[x]!=f[y] for x,y in edges(N)),N)
def wt(f):
    a=list(f)
    j=1
    while j<len(f):
        for t in range(len(a)):
            if not t&j:a[t],a[t+j]=a[t]+a[t+j],a[t]-a[t+j]
        j*=2
    return a
def entropy(p):
    return fsum(-y*log(y) for y in p if y)
def flow(b,cap):
    """Integer data, integer capacity, returns total residual before division by N."""
    N=len(b)
    need(all(isinstance(x,int) for x in b) and isinstance(cap,int) and cap>=0)
    src=N
    dst=N+1
    arcs=[{} for _ in range(N+2)]
    E=edges(N)
    for x,y in E:
        arcs[x][y]=arcs[y][x]=cap
    for x,q in enumerate(b):
        if q>0:
            arcs[src][x]=q
            arcs[x][src]=0
        if q<0:
            arcs[dst][x]=0
            arcs[x][dst]=-q
    total=0
    while True:
        parent={src:None}
        que=deque([src])
        while que and dst not in parent:
            x=que.popleft()
            for y,c in arcs[x].items():
                if c>0 and y not in parent:
                    parent[y]=x
                    que.append(y)
        if dst not in parent:break
        path=[]
        y=dst
        while y!=src:
            x=parent[y]
            path.append((x,y))
            y=x
        r=min(arcs[x][y] for x,y in path)
        total+=r
        for x,y in path:
            arcs[x][y]-=r
            arcs[y][x]+=r
    div=[0]*N
    for x,y in E:
        value=cap-arcs[x][y]
        need(abs(value)<=cap and value==arcs[y][x]-cap)
        div[x]+=value
        div[y]-=value
    val=sum(abs(y-z) for y,z in zip(b,div))
    need(val==sum(map(abs,b))-2*total)
    # A sign with the same dual value supplies an independent optimality certificate.
    g=[1 if x in parent else -1 for x in range(N)]
    need(val==sum(x*y for x,y in zip(b,g))-2*cap*sum(g[x]!=g[y] for x,y in E))
    return val

def cuts(b,cap):
    """Direct enumeration, using oriented disagreements and no flow routines."""
    N=len(b)
    n=N.bit_length()-1
    return max(sum(f[x]*b[x] for x in range(N))
               -cap*sum(f[x]!=f[x^(1<<i)] for x in range(N) for i in range(n))
               for f in product((-1,1),repeat=N))
