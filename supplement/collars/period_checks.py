"""Periodic pricing and the constant label. Finite numerical diagnostics only."""
from matrix_checks import price
from field import *

def flats(n):
    result={(0,)}
    for x in cube(n):
        result.update([tuple(sorted(set(W)|{x^w for w in W})) for W in result])
    return sorted(result)

def cosets(n,W):
    return sorted({tuple(sorted(s^w for w in W)) for s in cube(n)})

def annihilator(n,W):
    return tuple(z for z in cube(n) if not any((z&w).bit_count()%2 for w in W))

def edgegroups(n,U):
    d=defaultdict(list)
    for j,(x,z,i) in enumerate(edges(n)):
        d[i,min(min(u^x,u^z) for u in U)].append(j)
    return d.values()

def Walsh(A):
    return [[x/len(A) for x in wht(col)] for col in zip(*(wht(row) for row in A))]

def minus(A,s):
    return [[r-(s[i] if i==j else 0) for j,r in enumerate(row)] for i,row in enumerate(A)]

def sub(A,D):
    return [[A[x][z] for z in D] for x in D]

def verify(n,W,y,a):
    N=1<<n
    B=Walsh(price(n,y,10))
    for x,z in product(cube(n),repeat=2):
        if x^z not in W: eq(B[x][z],0.)
    bm=min(eigen(B)[0])
    need(bm>1e-12)
    lam=min(bm,1.)
    t=-log(lam)
    V=[0.]*N
    for (x,z,i),b in zip(edges(n),y,strict=True):
        V[x]+=exp(-b)
        V[z]+=exp(-b)
    mu=fsum(min(1.,c) for c in V)/N
    le(mu,2*lam)
    T=-log(mu)
    if T>=8:
        le(log(fsum(exp(2*T/(8-log(min(1.,c)))) for c in V)/N),2+9/T)
    D=Walsh(price(n,y,9))
    off=Walsh(diag(N,V))
    D=[[x-z for x,z in zip(v,u)] for v,u in zip(D,off)]
    le(0.,min(eigen(minus(D,[0.]+[max(T-8,0.)]*(N-1)))[0]))
    b0=[lam/16+(max(t-10,0.) if x else 0.) for x in range(N)]
    le(0.,min(eigen(minus(Walsh(price(n,y,16)),b0))[0]))
    need(sum(exp(-a*w.bit_count()/2) for w in W if w)<=exp(-16)*(1+1e-12))
    p=[None]*N
    for C in cosets(n,W):
        d=D0=min(eigen(sub(B,C))[0])
        for x in C:p[x]=(b0[x] if 0 in C else d)+a*x.bit_count()
        if 0 not in C:le(sum(exp(-a*x.bit_count()) for x in C),1/40)
    le(sum(exp(-p[x]) for x in W),1-lam/40)
    z=fsum(exp(-t) for t in p)
    le(z,1.)
    # Price after normalization, also check order before normalization.
    test=Walsh(price(n,y,16+a))
    le(0.,min(eigen(minus(test,p))[0]))
    le(0.,min(eigen(minus(test,[q+log(z) for q in p]))[0]))
    return ('capped' if bm>=1 else ('small' if t>10 else 'middle'))

def orbit(v,W,b):
    u=stats(v)
    U=annihilator(u.n,W)
    C=cosets(u.n,W)
    L=A=0.
    E=list(edges(u.n))
    for g in edgegroups(u.n,U):
        m=fsum(wd(v[x])+wd(v[z]) for x,z,i in [E[j] for j in g])/u.W
        q=fsum(wd(diff(v[x],v[z])) for x,z,i in [E[j] for j in g])/(2*u.W)
        if q:
            L+=q*log(m/q)
            A+=m*binary(q/m)
    le(u.L,L)
    le(A,L+u.I)
    le(H([sum(u.p[x] for x in c) for c in C]),A)
    R=max([1]+[sum(exp(-b*x.bit_count()) for x in c if x) for c in C])
    le(u.H,A+b*u.I+binary(1-u.p[0])+(1-u.p[0])*log(R))

def main():
    rng=Random(2561)
    groups=0
    C=Counter()
    for n in range(1,5):
        G=flats(n)
        need(len(G)==(2,5,16,67)[n-1])
        for W in G:
            groups+=1
            U=annihilator(n,W)
            need(len(U)*len(W)==1<<n)
            a=8 if len(W)==1 else max(8,2*(log(len(W))+16)/min(w.bit_count() for w in W if w))
            O=edgegroups(n,U)
            for lo,hi in [(0.,3.),(1.,8.),(12.,20.)]:
                y=[None]*(n*2**(n-1))
                for g in O:
                    v=rng.uniform(lo,hi)
                    for j in g:y[j]=v
                C[verify(n,W,y,a)]+=1
    print('Subspaces in dimensions 1..4',groups,'full price tests by ground value',dict(sorted(C.items())))
    N=S=0
    for kind,v in families():
        a=stats(v)
        if kind=='sign':
            le(binary(1-a.p[0]),2*log(2)*a.I)
            S+=1
        for W in flats(a.n):
            orbit(v,W,rng.choice((0.,.5,1.,3.)))
            N+=1
    print('Orbit comparisons',N,'sign nonempty-event comparisons',S)
    # A spike in V at one vertex and its neighbors with a large range of weights.
    for n in range(2,6):
        W=tuple(cube(n))
        for b in (.1,9.,15.):
            y=[b if x==0 else 22. for x,z,i in edges(n)]
            verify(n,W,y,2*(log(len(W))+16))
    print('Additional nonuniform potential tests',12)
if __name__=='__main__':
    main()
