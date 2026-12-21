"""Local checks of parity moves and the variational constraint."""
from collections import Counter, defaultdict
from itertools import product
from math import log,log2,fsum,sqrt
from pathlib import Path
import json
from functools import lru_cache
import sys
from skew_checks import walsh,need,phase
from screen import powers

def data(u):
    N=len(u)
    a=walsh(u)
    W=sum(s.bit_count()*x*x for s,x in enumerate(a))
    T=fsum((x*x)*log2((N*N)/(x*x)) for x in a if x)
    return a,W/(N*N),T/(N*N)

def benchmark(n):
    N=1<<n
    a,I,H=data([-1]+[1]*(N-1))
    need(I==2*n/N,'benchmark')
    return H/I

def score(u,C):
    _,W,T=data(u)
    return T-C*W

@lru_cache(None)
def compare(u,v,n):
    # Equal supports. Multiply F(u)-F(v) by (len u)^2 times N^2 I0.
    N=1<<n
    A=walsh(u);B=walsh(v)
    need(len(A)==len(B) and sum(a*a for a in A)==sum(b*b for b in B),'norm comparison')
    w=sum(i.bit_count()*(a*a-b*b) for i,(a,b) in enumerate(zip(A,B)))
    terms=[(a*a,-2*n*N*a*a) for a in A if a]+[(b*b,2*n*N*b*b) for b in B if b]
    terms.extend([(N*N,-w*N*N),((N-2)**2,w*(N-2)**2),(4,4*w*(N-1))])
    return powers(terms)

def add(v,w,sgn=1):return tuple(a+sgn*b for a,b in zip(v,w))

def binary(x):
    if x<=0 or x>=1:return 0.
    return -x*log2(x)-(1-x)*log2(1-x)

def split(u,X):
    n=len(u).bit_length()-1
    Y=(2**n-1)^X
    xx=[x for x in range(2**n) if x&X==x]
    yy=[y for y in range(2**n) if y&Y==y]
    slices=[tuple(u[x+y] for x in xx) for y in yy]
    # In this layout the row index is the integer on the selected coordinates.
    return xx,yy,slices

def test(u,X,C,onlymax,all_subsets=True):
    xx,yy,slices=split(u,X)
    m=len(xx); L=len(yy)
    groups=defaultdict(list)
    spec=[walsh(row) for row in slices]
    base=score(u,C)
    counts=Counter()
    tol=2.e-9
    for y,row in enumerate(spec):
        for r,z in enumerate(row):
            if abs(z)==m and (all_subsets or r!=0):groups[r].append(y)
    for r,choices in groups.items():
        for mask in (range(1,1<<len(choices)) if all_subsets else [2**len(choices)-1]):
            E={v for j,v in enumerate(choices) if mask>>j&1}
            w=tuple(spec[j][r]//m if j in E else 0 for j in range(L))
            w0,ww,tw=data(w)
            mu=len(E)/L
            v=tuple(0 if y in E else spec[y][r]/m for y in range(L))
            V,wv,tv=data(v)
            M=sum(a*a for a,c in zip(V,w0) if c)/(L*L)
            need(sum(x*y for x,y in zip(V,w0))==0,'zero mean')
            LR=score(add(v,w),C)-score(v,C)-score(w,C)
            var=[]
            for j,a in enumerate(w0):
                if a:
                    p=a*a/(L*L*mu)
                    var.append((p,-log2(p)-C*j.bit_count()))
            mean=sum(p*x for p,x in var)
            sd=sqrt(sum(p*(x-mean)**2 for p,x in var))
            need(abs(LR)<=(9+2*sd)*sqrt(mu*M)+tol,'centered original cost')
            counts['source']+=1
            counts['overlap']+=int(M>0)
            required=mu
            for j in range(m):
                row=tuple(0 if y in E else spec[y][j]/m for y in range(L))
                A,wr,tr=data(row)
                delta=tr+tw-.5*(data(add(row,w))[2]+data(add(row,w,-1))[2])
                collision=0
                for a,c in zip(A,w0):
                    s=a*a+c*c
                    if s:
                        collision+=s*(binary(c*c/s)+1-binary(.5+abs(a*c)/s))/(L*L)
                need(abs(delta-collision)<tol,'entropy collision formula')
                x=sum(a*a for a,c in zip(A,w0) if c)/(L*L*mu)
                B=(1+x)*log2(1+x)-(x*log2(x) if x else 0)+2*min(1,x)/log(2)
                need(-tol<=delta<=mu*min(4*sqrt(x),B)+tol,'collision bound')
                values=[]
                for sgn in (1,-1):
                    new=list(u)
                    for y in E:
                        for z,a in enumerate(xx):
                            new[a+yy[y]]=sgn*w[y]*phase(z&j)
                    values.append(score(new,C))
                diff=base-fsum(values)/2
                cost=C*(r.bit_count()-j.bit_count())
                need(abs(diff-(LR+delta-cost*mu))<tol,'move identity')
                if onlymax:
                    need(base+tol>=max(values),'local optimality')
                    t=cost-LR/mu
                    required+=mu*max(max(t,0)**2/16,2**(t-3/log(2))-1,0)
                counts['comparisons']+=1
                counts['negative']+=int(diff< -tol)
            if onlymax:need(required<=sum(a*a for a in u)/len(u)+tol,'destination count')
    return counts

def ternary():
    for n in range(1,4):
        C=benchmark(n)
        best={}
        tables=list(product((-1,0,1),repeat=1<<n))
        for u in tables:
            key=tuple(map(abs,u))
            if key not in best or compare(u,best[key],n)>0:best[key]=u
        groups=Counter();obs=Counter()
        for u in tables:
            win=compare(u,best[tuple(map(abs,u))],n)==0
            groups['max']+=int(win)
            for X in range(1,1<<n):
                c=test(u,X,C,win)
                obs+=c
                if win:groups+=c
        need(groups['negative']==0 and ((obs['negative']>0)==(n>1)),'optimality required')
        print('ternary n',n,'tables',len(tables),'support maximizers',groups['max'],
              'all moves',obs['comparisons'],'overlap sources',obs['overlap'],
              'optimal moves',groups['comparisons'],'negative outside optimum',obs['negative'],flush=True)
        compare.cache_clear()

def optima(root):
    winners=json.loads((root/'point-ties.json').read_text())
    for n in range(1,7):
        C=benchmark(n)
        total=Counter(); comparisons=0;variations=0
        for row in winners[str(n)]:
            m=int(row,16)
            u=tuple(1-2*((m>>x)&1) for x in range(1<<n))
            for i in range(n):
                b=1<<i
                a=tuple((u[x]+u[x+b])//2 for x in range(1<<n) if not x&b)
                h=tuple((u[x]-u[x+b])//2 for x in range(1<<n) if not x&b)
                need(abs(score(u,C)-score(a,C)-score(h,C)+C*sum(y*y for y in h)/len(h))<1.e-9,'split identity')
                comparisons+=1
                for t in (a,h):
                    if n<=4 or sum(map(abs,t))<=4:
                        for q in product(*[(0,) if z==0 else (1,-1) for z in t]):
                            need(compare(t,q,n)>=0,'signed support')
                            variations+=1
                total+=test(u,b,C,True,False)
        print('point n',n,'splits',comparisons,'signings',variations,'parity moves',total['comparisons'],flush=True)
        compare.cache_clear()

if __name__=='__main__':
    ternary()
    optima(Path(sys.argv[1]) if len(sys.argv)==2 else Path(__file__).parent/'records')
    print('PASS. Integer powers for ranking signings, numerical diagnostics for the real inequalities.')
