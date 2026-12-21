"""Square classes of changing edges, sign cuts and weighted Fourier mass."""
from collections import Counter, defaultdict
from itertools import combinations
from random import Random
from math import log2
from walks import need

def fw(v):
    a=v.copy()
    h=1
    while h<len(a):
        for j in range(0,len(a),2*h):
            for i in range(j,j+h):
                a[i],a[i+h]=a[i]+a[i+h],a[i]-a[i+h]
        h*=2
    return a


def square_classes(f,k):
    N=len(f)
    bits=[1<<i for i in range(k)]
    edges={(x,b) for x in range(N) for b in bits if not x&b and f[x]!=f[x|b]}
    parent={e:e for e in edges}
    def find(e):
        while e!=parent[e]:
            parent[e]=parent[parent[e]]
            e=parent[e]
        return e
    for a,b in combinations(bits,2):
        for x in range(N):
            if x&(a|b):
                continue
            changing=[e for e in ((x,a),(x,b),(x|a,b),(x|b,a)) if e in edges]
            need(len(changing)%2==0,"face parity")
            for e in changing[1:]:
                parent[find(e)]=find(changing[0])
    classes=defaultdict(set)
    for e in edges:
        classes[find(e)].add(e)
    return sorted(classes.values(),key=lambda c:min(c))


def derive(f,k):
    N=len(f)
    classes=square_classes(f,k)
    sizes=[]
    cuts=[]
    signs=[]
    for C in classes:
        # Integral on the tree x -> x with lowest bit cleared.
        h=[0]*N
        for x in range(1,N):
            b=x&-x
            y=x^b
            h[x]=h[y]+(f[x]-f[y] if (y,b) in C else 0)
        x,b=min(C)
        shift=f[x]-h[x]
        h=[s+shift for s in h]
        need(set(h)=={-1,1}, "sign lift")
        for y in range(N):
            for i in range(k):
                b=1<<i
                if y&b:
                    continue
                need((h[y]!=h[y|b])==((y,b) in C), "support")
                if (y,b) in C:
                    need((h[y],h[y|b])==(f[y],f[y|b]), "boundary agreement")
        value=1 if sum(h)<=0 else -1
        A=frozenset(y for y in range(N) if h[y]==value)
        sizes.append(len(A))
        cuts.append(A)
        signs.append(value)
    for A,B in combinations(cuts,2):
        need(A<B or B<A or A.isdisjoint(B),"laminar")
    root=set(range(N)).difference(*cuts)
    need(root,"uncovered root")
    s=f[min(root)]
    need(all(f[x]==s+2*sum(v for v,A in zip(signs,cuts) if x in A) for x in range(N)),"linear formula")
    for i,A in enumerate(cuts):
        depth=sum(A<=B for B in cuts)
        need(signs[i]==s*(-1)**depth,"alternating")
    return classes,cuts,signs,s


def check(f,k,hall=True):
    N=len(f)
    classes,cuts,signs,base=derive(f,k)
    a=fw(f)
    mass=[u*u*S.bit_count() for S,u in enumerate(a)]
    need(sum(mass)==2*N*sum(map(len,classes)),"influence")
    sat=[]
    cost=[]
    for C,A in zip(classes,cuts):
        b=fw([int(x in A) for x in range(N)])
        active={S for S,u in enumerate(b) if S and u}
        sat.append(active)
        l=sum(map(abs,b))
        d=max(map(int.bit_count,active))
        need(l<=len(A)*2**d,"denominator bound")
        cost.append(l/len(A))
        need(len(A)<=len(C),"Poincare")
    if hall:
        # Restrict each class projection to directions i, testing all
        # subfamilies by the dual Hall condition on class subsets.
        for mask in range(1<<len(cuts)):
            bad=set().union(*(v for i,v in enumerate(sat) if (mask>>i)&1))
            for i in range(k):
                p=sum(u*u for S,u in enumerate(a) if S&(1<<i) and S not in bad)
                cap=2*N*sum(sum(b==(1<<i) for _,b in C) for j,C in enumerate(classes) if not (mask>>j)&1)
                need(p<=cap,"coordinate Hall bound")
    for cut in set(cost):
        remove=[A for A,c in zip(cuts,cost) if c>cut]
        keep=[(A,v) for A,v in zip(cuts,signs) if not any(A<=B for B in remove)]
        g=[base+2*sum(v for A,v in keep if x in A) for x in range(N)]
        need(all(abs(a)==1 for a in g),"pruned signs")
        need(all(f[x]==g[x] or any(x in B for B in remove) for x in range(N)),"pruning error")
    H=sum(2*(u/N)**2*log2(N/abs(u)) for u in a if u)
    R=sum(len(A)*log2(c)/N for A,c in zip(cuts,cost))
    I=sum(mass)/N**2
    # Check the stronger nonempty entropy estimate from the tail integral.
    need(H<=8*R+5*log2(2.718281828459045)*I+1e-9,"entropy diagnostic")
    return len(cuts),max((sum(A<=B for B in cuts) for A in cuts),default=0)


def main():
    rng=Random(21206)
    for k,num in [(1,2),(2,8),(3,128),(4,32768),(5,400),(6,50),(7,30),(8,10)]:
        ct=Counter()
        for j in range(num):
            if k<=4:
                f=[(-1)**((j>>x)&1) for x in range(1<<k)]
            else:
                rate=rng.choice([.04,.1,.2,.35,.5])
                f=[-1 if rng.random()<rate else 1 for x in range(1<<k)]
            ct[check(f,k,hall=k<=4 or j<20)]+=1
        print(k,num,"tables, counts by (classes, depth)",dict(sorted(ct.items())),flush=True)
    for k in [7,11]:
        f=[(-1)**sum(x.bit_count()>=t for t in range(1,k+1,2)) for x in range(1<<k)]
        print("concentric layers",k,check(f,k))
    print("PASS. All tables through four bits modulo global sign, larger samples and nested examples.")

if __name__=='__main__':
    main()
