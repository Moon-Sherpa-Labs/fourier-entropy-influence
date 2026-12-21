"""Small dense real matrices, no external dependencies."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'conductance'))
from core import *
from math import copysign, hypot

def eigen(A):
    """Jacobi sweeps, eigenvectors returned as a list of columns."""
    n=len(A)
    V=diag(n,[1.]*n)
    a=[list(row) for row in A]
    for sweep in range(40):
        changed=False
        for i in range(n):
            for j in range(i):
                b=a[i][j]
                if abs(b)<1e-15:continue
                changed=True
                t=(a[j][j]-a[i][i])/(2*b)
                t=copysign(1.,t)/(abs(t)+hypot(1,t))
                c=1/hypot(1,t)
                s=c*t
                a[i][i]-=t*b
                a[j][j]+=t*b
                a[i][j]=a[j][i]=0.
                for k in range(n):
                    if k!=i and k!=j:
                        u,v=a[i][k],a[j][k]
                        a[i][k]=a[k][i]=c*u-s*v
                        a[j][k]=a[k][j]=s*u+c*v
                    u,v=V[i][k],V[j][k]
                    V[i][k],V[j][k]=c*u-s*v,s*u+c*v
        if not changed:break
    need(not changed,'Jacobi failed')
    D=[a[i][i] for i in range(n)]
    for d,v in zip(D,V):
        eq(dot(v,v),1)
        for r,u in zip(A,v):eq(dot(r,v),d*u)
    return D,V

def op(w,V):
    return matmul(list(zip(*V)),[[a*t for a in v] for t,v in zip(w,V)])

def rate(n,B):
    return lap(n,{(x,y):int((x,y) in B) for x,y,i in edges(n)})

def graphs():
    rng=Random(332113)
    for n in range(6):
        E=[(x,y) for x,y,i in edges(n)]
        count=1<<len(E) if n<=2 else 18
        for k in range(count):
            if n<3:
                B=[e for i,e in enumerate(E) if (k>>i)&1]
            elif k<=n:
                B=[(x,y) for x,y,i in edges(n) if i<k]
            else:
                u=rng.random()
                B=[e for e in E if rng.random()<u]
            yield n,set(B)
