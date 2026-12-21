"""Small local, sequential graph and spectrum checks. No external packages."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'replacements'))
from common29 import *
from math import cos,sin,pi,cosh,hypot
from itertools import permutations

def inner(f,g):
    return fsum(x*y for x,y in zip(f,g))/len(f)

def norm(f):
    return sqrt(inner(f,f))

def diff(f,g):
    return [x-y for x,y in zip(f,g)]

def spec(f):
    z=wht(f)
    m=fsum(x*x for x in z)
    return 0.0 if not m else fsum((x*x/m)*log(m/(x*x)) for x in z if x)

def edges(n):
    return [(x,x|1<<i) for x in cube(n) for i in range(n) if not x>>i&1]

def energy(f,B):
    return fsum((f[x]-f[y])**2 for x,y in B)/len(f)

def lap(f,B):
    w=[0]*len(f)
    for x,y in B:
        v=f[x]-f[y]
        w[x]+=v
        w[y]-=v
    return w

def counts(f,B):
    s=[0]*len(f)
    for x,y in B:
        if f[x]!=f[y]:
            s[x]+=1
            s[y]+=1
    return s

def connected(N,B):
    p=list(range(N))
    def root(x):
        while p[x]!=x:
            p[x]=p[p[x]]
            x=p[x]
        return x
    for x,y in B:
        p[root(x)]=root(y)
    return len(set(root(x) for x in range(N)))

def eigen(N,B):
    # Jacobi rotations, checked by residual and orthonormality.
    A=[[0.]*N for _ in range(N)]
    for x,y in B:
        A[x][x]+=1
        A[y][y]+=1
        A[x][y]-=1
        A[y][x]-=1
    V=[[float(i==j) for j in range(N)] for i in range(N)]
    for _ in range(90):
        err=0.
        for p in range(N):
            for q in range(p):
                apq=A[p][q]
                err=max(err,abs(apq))
                if abs(apq)<3e-15:continue
                r=(A[q][q]-A[p][p])/(2*apq)
                t=(1 if r>=0 else -1)/(abs(r)+hypot(1,r))
                c=1/sqrt(1+t*t)
                s=t*c
                A[p][p]-=t*apq
                A[q][q]+=t*apq
                A[p][q]=A[q][p]=0.
                for j in range(N):
                    u,v=V[p][j],V[q][j]
                    V[p][j],V[q][j]=c*u-s*v,s*u+c*v
                    if j in (p,q):continue
                    u,v=A[j][p],A[j][q]
                    A[j][p]=A[p][j]=c*u-s*v
                    A[j][q]=A[q][j]=s*u+c*v
        if err<4.e-14:break
    need(err<4.e-14)
    out=[]
    for j,u in enumerate(V):
        v=[x*sqrt(N) for x in u]
        val=A[j][j]
        need(norm(diff(lap(v,B),[val*x for x in v]))<2.e-12)
        eq(inner(v,v),1)
        for _,w in out:eq(inner(v,w),0)
        out.append((val,v))
    return sorted(out)

def examples():
    rng=Random(307)
    for n in range(2,6):
        N=1<<n
        E=edges(n)
        path=[x^(x>>1) for x in range(N)]
        yield n,list(zip(path,path[1:]))
        yield n,[(x,y) for x,y in E if x!=0]
        for i in range(36):
            B=[edge for edge in E if rng.random()<.64+.08*(i%4)]
            if connected(N,B)==1:yield n,B
