from common30 import *

def check(m,r,cases):
    b=1<<r
    p=Fr(1,b)
    c=1-2*p
    n=m*r+1
    N=1<<n
    X=range(N)
    masks=[(b-1)<<(r*i) for i in range(m)]
    U=[par(x>>(r*m)) for x in X]
    Z=[sum(not x&mask for mask in masks) for x in X]
    F=tuple(u*(-1)**z for u,z in zip(U,Z))
    W=[[] for i in masks]
    for x in X:
        q=[-1 if not mask&x else 1 for mask in masks]
        for i in range(m):
            z=0
            for order in permutations(range(m)):
                j=order.index(i)
                z+=c**j*prod(q[k] for k in order[j+1:])
            val=z/len(list(permutations(range(m))))
            W[i].append(val)
            need(abs(val)<=(1-c**m)/(2*m*p))
        need(prod(q)-c**m==-2*sum((int(not x&mask)-p)*w[x] for mask,w in zip(masks,W)))
    if cases is None:cases=signs(n)
    else:
        rng=Random(n+241)
        cases=[F,(1,)*N,tuple(U),tuple(-s for s in F)]+[
            tuple(rng.choice((-1,1)) for x in X) for _ in range(cases)]
    count=changes=sharp=0
    for g in cases:
        legs=[sum(g[x&~mask]!=g[x] for mask in masks) for x in X]
        D=max(size(s) for s,z in enumerate(wht(g)) if z)
        sp=max(counts(g,edges(n)))
        need(max(legs)<=D*D and D<=sp*sp)
        rr=Fr(sum(u*y for u,y in zip(F,g)),N)
        base=Fr(sum(u*y for u,y in zip(U,g)),N)
        B=Fr(sum(legs),N*m)
        need(abs(rr-c**m*base)<=2*(1-c**m)*B)
        deficit=max(Fr(0),(1-p)*abs(rr)-B)
        rhs=c*c*(1-p)*(1-rr**2)/(4*m*p)
        need(deficit**2<=rhs)
        sharp+=int(abs(rr)==1 and B==1-p)
        for mask,w in zip(masks,W):
            need(sum((int(not x&mask)-p)*U[x]*w[x]*g[x] for x in X)
                 ==p*sum(U[x]*w[x]*(g[x&~mask]-g[x]) for x in X))
        # Independently average at each possible number of triggered blocks.
        by=[0]*(m+1)
        for x in X:by[Z[x]]+=U[x]*g[x]
        def mid(t):
            return sum(t**i*((1-t)/(b-1))**(m-i)*Fr(v,2) for i,v in enumerate(by))
        need(c**m*mid(-p/c)==rr)
        vals=[mid(Fr(i,m)) for i in range(m+1)]
        need(all(v==0 for j,v in enumerate(finite_diffs(vals)) if j>D))
        a0,a1=Fr(1),1/c
        for i in range(D):
            a0,a1=a1,2*a1/c-a0
        need(abs(rr)<=c**m*a0)
        changes+=sum(legs)
        count+=1
    print('m r signs resets changed planted equalities',m,r,count,changes,sharp)

check(1,2,None)
for m,r in [(2,2),(3,2),(2,3),(3,3),(4,2)]:check(m,r,15)
for r in (4,8,16,32,48):
    p=2.**(-r)
    t=-log1p(-2*p)
    print('r normalized asymptotic coefficient',r,round(t/(acosh(1/(1-2*p))*sqrt(p)),7))
print('PASS. Exact finite signs and reset identities. Last comparison is numerical.')
