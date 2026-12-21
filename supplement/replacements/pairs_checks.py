"""Integer atom expansion, all orientations and conditional class laws in toy products."""
from common29 import *

def atom(n,X,P,sig,c):
    Y=[sig*par(t&X)*prod((par(t&a)+par(t&b))//2 for a,b in P) for t in cube(n)]
    u=wht(Y)
    labels={X}
    for a,b in P:
        need(a!=b and size(a)==size(b))
        labels={s|y for s in labels for y in (a,b)}
    need(len(labels)==2**len(P) and set(polar(u))==labels)
    need(all(u[s]==sig*2**(n-len(P)) for s in labels))
    need(set(Y)<={-1,0,1} and sum(y*y for y in Y)==2**(n-len(P)))
    c['atoms']+=1
    c['orientations']+=len(labels)
    return labels

def verify(n,F,groups,variants,c):
    p=wht(F)
    mean=Counter()
    W=sum(map(abs,p))
    EY=0
    for key,D in groups.items():
        a=p[D[0]]
        need(a and all(p[i]==a for i in D))
        seen=Counter()
        k=None
        for X,P in variants(key):
            if k is None:k=len(P)
            need(k==len(P))
            labels=atom(n,X,P,1 if a>0 else -1,c)
            seen.update(labels)
        need(set(seen)==set(D) and len(set(seen.values()))==1)
        q=Fr(len(D)*abs(a),W)
        EY+=q/2**k
        for s,w in seen.items():
            mean[s]+=q*Fr(w,sum(seen.values()))*(1 if a>0 else -1)
        c['uniform classes']+=1
    need(all(mean[i]==Fr(p[i],W) for i in range(2**n)))
    scale=Fr(W,2**n)
    need(scale*EY>=1)
    need(scale**2*EY>=1)
    c['mean projections']+=1

def run_type(f,m,c):
    r=len(f).bit_length()-1
    n=r*m
    F=[prod(f[(t>>i*r)%(1<<r)] for i in range(m)) for t in cube(n)]
    h=defaultdict(list)
    for s in polar(wht(F)):
        h[tuple(sorted((s>>i*r)%(1<<r) for i in range(m)))].append(s)
    def variants(q):
        k=min(m//2,m-max(Counter(q).values()))
        for perm in permutations(range(m)):
            X=sum(q[i]<<(perm[i]*r) for i in range(k,m-k))
            P=[]
            for j in range(k):
                a,b=q[j],q[m-k+j]
                i,h=perm[j]*r,perm[m-k+j]*r
                P.append(((a<<i)|(b<<h),(a<<h)|(b<<i)))
            yield X,P
    verify(n,F,h,variants,c)

def columns(r,m,c):
    n=r*m
    F=[par(gateword(t,m,r)) for t in cube(n)]
    groups=defaultdict(list)
    for s in polar(wht(F)):
        v=[(s>>i*r)%(1<<r) for i in range(m)]
        b=tuple((z&-z).bit_length()-1 if z else r for z in v)
        cols=tuple((tuple(1<<(r*i+j) for i in range(m) if b[i]==d),
                    sum(v[i]>>j&1 for i in range(m) if b[i]==d))
                   for d in set(b) for j in range(d+1,r))
        groups[b,cols].append(s)
    def variants(key):
        b,cols=key
        base=sum(1<<(r*i+z) for i,z in enumerate(b) if z<r)
        for shuffles in product(*(permutations(C) for C,w in cols)):
            X=base
            P=[]
            for perm,(C,w) in zip(shuffles,cols):
                k=min(w,len(C)-w)
                X+=sum(perm[k:w])
                P.extend(zip(perm[:k],perm[w:w+k]))
            yield X,P
    verify(n,F,groups,variants,c)

def symmetric(n,c):
    def variants(j):
        k=min(j,n-j)
        for perm in permutations(1<<i for i in range(n)):
            yield sum(perm[k:j]),list(zip(perm[:k],perm[j:j+k]))
    for profile in product((-1,1),repeat=n+1):
        F=[profile[size(i)] for i in cube(n)]
        h=defaultdict(list)
        for s in polar(wht(F)):h[size(s)].append(s)
        verify(n,F,h,variants,c)
        p=square(weights(F))
        le(log(4)*sum(x*min(size(s),n-size(s)) for s,x in p.items()),H(p.values()))
        c['profiles']+=1

def variance(c):
    # One-exception on two bits. At level 1 use a single half sum.
    F=(-1,1,1,1)
    v=((-1,0,0,1),(1,1,1,1),(-1,1,1,-1))
    mass=(2,1,1)
    need(all(sum(q*y[i] for q,y in zip(mass,v))==2*F[i] for i in range(4)))
    E=Fr(sum(q*sum(x*x for x in y) for q,y in zip(mass,v)),16)
    for m in range(1,8):
        err=0
        for p in product(range(3),repeat=m):
            z=prod(mass[j] for j in p)
            delta=sum((2*sum(v[j][i] for j in p)-m*F[i])**2 for i in range(4))
            err+=z*delta
            c['sample sums']+=1
        need(Fr(err,4**(m+1)*m*m)==(4*E-1)/m)

if __name__=='__main__':
    c=Counter()
    for r,m in ((1,4),(2,3),(3,2)):
        for f in signs(r):run_type(f,m,c)
    for r,m in ((2,3),(3,2),(3,3),(4,2)):
        columns(r,m,c)
    for n in range(1,5):symmetric(n,c)
    variance(c)
    print('Signed exchange and sampling checks',dict(c))
    print('r, lower/I, pair upper/I, cover upper/I')
    for r in (3,5,10,32,128,512):
        p=2.**(-r)
        nu=4*p*(1-p)
        I=2*r*p
        h=-nu*log(nu)-(1-nu)*log1p(-nu)
        H0=h+nu*(r*log(2)+log1p(-p))
        J=h+nu*(r*log(5/4)+log1p(-(4/5)**r))
        print(r,*(format(x,'.8f') for x in (H0/(2*I)-log(2),H0/(2*I)-(1-nu/I)*log(2),J/(2*I))))
