"""Small local checks. Unnormalized integer Walsh transforms, entropy in nats."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'lattice'))
from helper import *

def binary(x):
    return eta(x)+eta(1-x)

def psi(x):
    return log(2)-binary(min(1.,.5+sqrt(x*(1-x))))

def phi2(x):
    return binary(x)+psi(x)

def edges(n):
    for x in cube(n):
        for i in range(n):
            if not x&(1<<i):
                yield x,x^(1<<i),i

def vec_wht(v):
    return list(zip(*(wht(col) for col in zip(*v))))

def vec_dist(u,v):
    return sum((x-y)**2 for x,y in zip(u,v))

def dot(u,v):
    return sum(x*y for x,y in zip(u,v))

def vec_weight(v):
    return [dot(a,a) for a in vec_wht(v)]

def sect(v,b):
    # Section on sites in mask b for each assignment of the remaining sites.
    return [[v[x|y] for y in sorted(subsets(b))] for x in subsets((len(v)-1)^b)]

def marginal(r,b):
    w=[0]*(1<<b.bit_count())
    for s,t in enumerate(r):
        w[pick(s,b)]+=t
    return w

def diag(n,d):
    return [[d[i] if i==j else 0 for j in range(n)] for i in range(n)]

def matmul(A,B):
    return [[dot(row,col) for col in zip(*B)] for row in A]

def lap(n,c):
    V=1<<n
    A=diag(V,[0]*V)
    for x,y,i in edges(n):
        t=c[x,y]
        A[x][x]+=t
        A[y][y]+=t
        A[x][y]-=t
        A[y][x]-=t
    return A

def gram(v):
    return [[dot(x,y) for y in v] for x in v]

def vec_cases(n,rng,count):
    units=[(5,0),(-5,0),(0,5),(0,-5)]+[(a*u,b*v) for a,b in [(3,4),(4,3)]
                                              for u,v in product((1,-1),repeat=2)]
    for _ in range(count):
        yield [rng.choice(units) for x in cube(n)]
