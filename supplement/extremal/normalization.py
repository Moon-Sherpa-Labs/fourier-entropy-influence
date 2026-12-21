"""Standalone unpruned checks from the graph and characters. No search imports."""
from fractions import Fraction
from collections import Counter
from itertools import combinations

def check(ok,context):
    if not ok:raise ValueError(context)

def graph(n):
    N=1<<n
    edges=[(x,y) for x,y in combinations(range(N),2) if (x^y).bit_count()==1]
    chars=[[(-1 if (s&x).bit_count()%2 else 1) for x in range(N)] for s in range(N)]
    check(2*len(edges)==n*N,('edge count',n))
    return edges,chars

def inspect(n,f,data):
    N=len(f)
    edges,chars=data
    minority=-1 if f.count(-1)<=N//2 else 1
    k=f.count(minority)
    inside=sum(f[x]==f[y]==minority for x,y in edges)
    cut=sum(f[x]!=f[y] for x,y in edges)
    flips=[sum(f[x]!=f[x^(1<<i)] for x in range(N)) for i in range(n)]
    coeff=[sum(a*b for a,b in zip(f,row)) for row in chars]
    mass=[a*a for a in coeff]
    check(sum(mass)==N*N,('Parseval',n,f))
    directional=[sum(mass[s] for s in range(N) if s&(1<<i)) for i in range(n)]
    check(directional==[N*d for d in flips],('per-bit sums',n,f))
    weighted=sum(s.bit_count()*w for s,w in enumerate(mass))
    check(n*k==2*inside+cut and sum(flips)==2*cut,('degree and oriented counts',n,f))
    check(weighted==2*N*cut,('weighted degree',n,f))
    return k,inside,cut,flips,coeff,Fraction(sum(flips),N),Fraction(weighted,N*N)

def examples():
    print('n case k e boundary direct Fourier')
    total=0
    for n in range(9):
        N=1<<n
        data=graph(n)
        # Every location through n=5. Vary the location and direction also above that.
        points=list(range(N)) if n<=5 else [N//3]
        pairs=data[0] if n<=5 else [(N//3,(N//3)^(1<<j)) for j in range(n)]
        cases=[('constant',(),None),('parity',(),None)]
        cases+=[('point',(a,),None) for a in points]
        cases+=[('pair',(a,b),(a^b).bit_length()-1) for a,b in pairs]
        shown=set()
        for name,A,j in cases:
            for sign in (1,-1):
                f=[sign*((-1)**x.bit_count() if name=='parity' else 1-2*(x in A)) for x in range(N)]
                k,e,b,flips,coeff,truth,spectral=inspect(n,f,data)
                if name=='constant':
                    expected=[0]*n
                    predicted=[sign*N]+[0]*(N-1)
                elif name=='parity':
                    expected=[N]*n
                    predicted=[0]*(N-1)+[sign*N]
                else:
                    expected=[2]*n if name=='point' else [0 if i==j else 4 for i in range(n)]
                    predicted=[sign*(N-2*len(A))]
                    for s in range(1,N):
                        p=sign*(-1)**((s&A[0]).bit_count())
                        predicted.append(-2*p if name=='point' else (0 if s&(1<<j) else -4*p))
                check(flips==expected and coeff==predicted,('example formulas',n,name,A,sign))
                if name=='pair' and n==1:check(k==e==b==0,'whole graph degeneracy')
                if name=='pair' and n==3:
                    check((k,e,b,truth,spectral)==(2,1,4,1,1),'adjacent edge')
                    # False influence only. The valid angular factor has a different derivation.
                    # See ../reconciliation/trace_checks.py for the two independent calculations.
                    wrong=Fraction(e+2*b,N)
                    check(wrong==Fraction(9,8) and wrong-truth==Fraction(e,N),'negative control')
                if name not in shown:
                    print(n,name,k,e,b,truth,spectral)
                    shown.add(name)
                total+=1
    print('named sign tests including global negatives',total)
    print('negative control n=3 adjacent pair (e+2b)/N = 9/8, both correct calculations = 1')

def census():
    for n in range(5):
        N=1<<n
        data=graph(n)
        seen=Counter()
        for mask in range(1<<N):
            f=[1-2*((mask>>x)&1) for x in range(N)]
            k,e,b,flips,coeff,truth,spectral=inspect(n,f,data)
            seen['all']+=1
            if k==0:continue
            # Direct structural tests for equality. No mask is dropped.
            top=sum(x.bit_count() for x in range(k))
            check(e<=top,('internal edge bound',n,mask))
            minority=-1 if f.count(-1)<=N//2 else 1
            vertices=[x for x,y in enumerate(f) if y==minority]
            half=N//2
            parts=[{x%half for x in vertices if x//half==j} for j in range(2)]
            U,V=sorted(parts,key=len)
            top1=lambda w:sum(x.bit_count() for x in range(len(w)))
            full=lambda w:sum((x^y).bit_count()==1 for x,y in combinations(w,2))==top1(w)
            eq=full(U) and full(V) and U<=V and top1(U)+top1(V)+len(U)==top
            check(eq==(e==top),('edge equality',n,mask))
            seen['edge']+=int(eq)
            varying=0
            for x in vertices:varying|=x^vertices[0]
            check(((1<<(2*e))==k**k)==(k==1<<varying.bit_count()),('subcube equality',n,mask))
            # H(X)=sum h(X_i) iff the joint probabilities factor exactly.
            mass=[a*a for a in coeff];mass[0]=0
            total=sum(mass)
            marg=[N*c for c in flips]
            iid=len(set(marg))==1
            if iid:
                m=marg[0]
                iid=all(w*total**(n-1)==m**s.bit_count()*(total-m)**(n-s.bit_count()) for s,w in enumerate(mass))
            check(iid==(abs(coeff[-1])==N),('entropy equality',n,mask))
            seen['iid']+=int(iid)
        print('unpruned n',n,'all',seen['all'],'nonconstant exact-edge equalities',seen['edge'],'entropy equalities',seen['iid'])
    print('PASS. Integer and rational checks only. No pruning.')

if __name__=='__main__':
    examples()
    census()
