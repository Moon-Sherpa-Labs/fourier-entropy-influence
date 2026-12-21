"""Numerical entropy inequalities on finite matrices, plus shift-law obstruction."""
from walklib import *
rng=Random(438226)
def S(K):
    vals,_=eigen(K)
    need(min(vals)>=-1e-10)
    return fsum(eta(max(0,u)) for u in vals)

def translated(K,mu):
    return [[sum(p*K[x^u][y^u] for u,p in enumerate(mu)) for y in range(len(K))]
            for x in range(len(K))]

def edge_terms(K,E):
    return [.5*(1-len(K)*K[x][y]) for x,y,_ in E]

def bound(a):
    return sum(binary(min(1.,max(0.,u))) for u in a)
def avg(z):return sum(z)/len(z)

trials=0
for n in range(1,4):
    N=1<<n
    E=list(edges(n))
    def fields():
        for f in signs(n):yield [(5*z,) for z in f]
        yield from vec_cases(n,rng,12)
    for f in fields():
        K=[[dot(x,y)/(25*N) for y in f] for x in f]
        p=[t/(25*N*N) for t in vec_weight(f)]
        a=edge_terms(K,E)
        le(S(K),2*bound(a)/N)
        h=H(p)
        eq(h,S(translated(K,[1/N]*N)))
        b=[rng.uniform(.1,3.) for e0 in E]
        c=[rng.uniform(.1,3.) for e0 in E]
        t=[rng.randrange(6) for _ in range(N)]
        t[0]+=1
        for mu in [[u/sum(t) for u in t],[int(x==0) for x in cube(n)],[1/N]*N]:
            L=translated(K,mu)
            D=n*log(2)-H(mu)
            s=S(L)
            le(h,s+D)
            Z=sum(1 for u in p if u)
            # Pieces indexed by largest occupied bit. Within a nonempty
            # piece only the lower bits change the character under conjugation.
            w=[p[0]]+[sum(p[1<<j:2<<j]) for j in range(n)]
            penalty=H(w)
            for j in range(n):
                if not w[j+1]:continue
                c0=sum(u>0 for u in p[1<<j:2<<j])
                penalty+=w[j+1]*min(log(c0),j*log(2)-H(marginal(mu,(1<<j)-1)))
            le(h,s+penalty)
            a1=edge_terms(L,E)
            le(s,2*bound(a1)/N)
            B={(x,y):t0 for (x,y,_),t0 in zip(E,b)}
            mb=[sum(v*B[min(x^u,y^u),max(x^u,y^u)] for u,v in enumerate(mu)) for x,y,i in E]
            eq(dot(a1,b),dot(a,mb))
            cost=2*sum(log1p(exp(-2*t0)) for t0 in b)/N
            le(cost,sum(1/t0 for t0 in b)/(N*e))
            le(s-4*dot(a1,b)/N,cost)
            le(h-4*dot(a,c)/N,D+cost+4*sum(max(0.,x-y) for x,y in zip(mb,c))/N)
            trials+=1
print('Shift, piecewise dephasing and weighted cost checks:',trials)
a=.25
need(4**8>3**9 and binary(a)>log(4)/3)
print('Rejected pointwise coefficient at k=3, exact 4^8 > 3^9, numerical excess',
      format(binary(a)-log(4)/3,'.10f'))
count=0
for k,m in [(3,1),(3,2),(4,1),(4,2),(5,1)]:
    a=2**(1-k)
    n=m*k
    N=1<<n
    mask=(1<<k)-1
    F=[(-1)**sum((x>>(j*k))&mask==0 for j in range(m)) for x in cube(n)]
    eq(H(weights(F)),m*(eta((1-a)**2)+mask*eta(a*a)))
    for typ in range(22):
        vals=[1 if typ==0 else int(x==0) if typ==1 else rng.randrange(7) for x in cube(n)]
        if not sum(vals):vals[0]=1
        mu=[z/sum(vals) for z in vals]
        D=n*log(2)-H(mu)
        cost=D
        for j in range(m):
            for i in range(k):
                nu=marginal(mu,(mask^(1<<i))<<(j*k))
                cost+=a*bound(nu)
                le(binary(a)-a*bound(nu),2*a*((k-1)*log(2)-H(nu)))
        le(m*k*binary(a)+(1-2*a*(k-1))*D,cost)
        if typ==0:eq(m*k*binary(a),cost)
        if n<=6:
            direct=[sum(z for u,z in enumerate(mu) if F[x^u]!=F[y^u]) for x,y,i in edges(n)]
            eq(cost,D+2*bound(direct)/N)
        count+=1
print('Product point examples, shift laws:',count)
