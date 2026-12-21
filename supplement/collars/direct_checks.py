"""Count discrepancies and all descent paths on small blocks. No pruning."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'leveled'))
from walklib import *

from math import factorial

def trial(k,m,l,inds,table):
    n=k*m+1
    par=1<<(n-1)
    bmask=sum(1<<i for i in inds)
    def b(x):
        return table[pick(x,bmask)]
    r=max(sum(table[x]!=table[x^(1<<i)] for i in range(len(inds))) for x in range(len(table)))
    need(k<=l<m)
    if r>=min(m+1,(k-1)*(l-k+1)):
        return None
    def blocks(x):
        return [((x>>(k*i))% (1<<k)).bit_count() for i in range(m)]
    def F(x):
        return (-1)**(blocks(x).count(0)+bool(x&par))
    def outward(x):
        for i,w in enumerate(blocks(x)):
            if w==1:
                for j in range(i*k,(i+1)*k):
                    if not (x>>j)&1:
                        yield x^(1<<j)
    starts=Counter()
    for zz in product(range(k),repeat=m):
        for u in (0,par):
            x=u+sum(1<<(i*k+z) for i,z in enumerate(zz))
            neigh=[x^par]+[x^(1<<(i*k+z)) for i,z in enumerate(zz)]
            need(all(F(x)!=F(y) for y in neigh))
            z=next(y for y in [x]+neigh if F(y)!=b(y))
            starts[z]+=1
    need(max(starts.values())<=k and len(starts)>=2*k**(m-1))
    count=0
    ends=set()
    cost=[]
    for a in (0,1):
        step=m-a-l+k*a
        paths=Counter({x:1 for x in starts if blocks(x).count(0)==a})
        initial=len(paths)
        growth=1
        for j in range(m-a,l-k*a,-1):
            after=Counter()
            for x,w in paths.items():
                children=list(outward(x))
                need(len(set(children))==len(children)==(k-1)*j)
                need(all(F(y)==F(x) and blocks(y).count(1)==j-1 for y in children))
                for y in children:
                    if b(y)==b(x):
                        after[y]+=w
                count+=len(children)
            growth*=(k-1)*j-r
            need(sum(after.values())>=initial*growth)
            paths=after
        need(not ends.intersection(paths))
        ends.update(paths)
        bound=2**step*factorial(step)
        need(all(w<=bound and k*a+blocks(x).count(1)==l and b(x)!=F(x) for x,w in paths.items()))
        cost.append(Fr(growth,bound))
    need(len(ends)>=2*k**(m-1)*min(cost))
    return count,len(starts),len(ends)

def main():
    rng=Random(2544)
    for k,m,l in [(2,3,2),(2,4,3),(3,4,3),(3,5,4)]:
        n=k*m+1
        logs=[]
        for j in range(3):
            for f in signs(j):
                logs.append(trial(k,m,l,rng.sample(range(n),j),f))
        hits=[x for x in logs if x is not None]
        print('k m l, tested, outside cap, descendants examined, starts, distinct ends per test summed',
              k,m,l,len(hits),len(logs)-len(hits),*map(sum,zip(*hits)))
    for k in range(6,17):
        f=[-1]+[1]*((1<<k)-1) if k<=10 else None
        I0=Fr(k,1<<(k-1))
        if f:
            need(influence(f)==2*k and Fr(total(weights(f)),len(f)**2)==I0)
        need(1/I0>k-1)
    print('One-point seed checks k=6..10 with direct transform, k=6..16 with symbolic formula')
    for k in (6,9,14,24):
        d=10**10
        w=sqrt(d)*log(d)
        m=floor((d-4*w-1)*2**(k-1)/k)
        l=floor(m*k/2**(k-1)+w)
        need(k<=l<m and m*k+1+d<=d*d)
        print('Illustrative d=10^10, k, forced s_max/d lower',k,round(min(m+1,(k-1)*(l-k+1))/d,7))

if __name__=='__main__':
    main()
