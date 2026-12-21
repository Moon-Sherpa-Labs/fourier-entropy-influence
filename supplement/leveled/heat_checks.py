"""Small walks. Exact lazy-chain counts and separate floating spectral checks."""
from walklib import *

def lazy(n,B,m):
    # Stay or propose a direction, with total denominator 2n.
    adj=[[] for _ in cube(n)]
    for x,y in B:
        adj[x].append(y)
        adj[y].append(x)
    count=0
    for root in cube(n):
        u=[int(y==root) for y in cube(n)]
        v=[1]+[0]*m
        for j in range(1,8):
            u=[(2*n-len(a))*u[x]+sum(u[y] for y in a) for x,a in enumerate(adj)]
            v=[(2*n-m)*t+((m-i+1)*v[i-1] if i else 0)
                +((i+1)*v[i+1] if i<m else 0) for i,t in enumerate(v)]
            need(sum(u)==sum(v)==(2*n)**j)
            hist=Counter()
            for y,t in enumerate(u):hist[(root^y).bit_count()]+=t
            s=r=0
            for i,t in enumerate(v):
                s+=hist[i]
                r+=t
                need(s<=r)
                count+=1
    return count

graphsSeen=Counter()
counts=prices=xc=returns=0
rng=Random(23112)
for n,B in graphs():
    N=1<<n
    R=rate(n,B)
    avg=2*len(B)/N
    m=min(R[i][i] for i in range(N))
    counts+=lazy(n,B,m) if n else 0
    graphsSeen[n]+=1
    D,V=eigen(R)
    need(min(D)>-1e-11)
    probes=list(signs(n)) if n<=2 else [tuple(rng.choice((-1,1)) for x in cube(n)) for _ in range(4)]
    P=[[u/(N*N) for u in weights(f)] for f in probes]
    IB=[2*sum(f[x]!=f[y] for x,y in B)/N for f in probes]
    spectral=vec_wht(list(zip(*V)))
    last=[float('inf')]*N
    for t in (.02,.07,.2,.4,.8,1.,2.,4.,8.):
        expD=[exp(-t*x) for x in D]
        K=op(expD,V)
        q=[sum(a*x*x for a,x in zip(expD,v))/N for v in spectral]
        Z=sum(q)
        eq(Z,sum(K[i][i] for i in range(N)))
        z=(1+exp(-2*t))/2
        le(Z,N*z**m)
        for x,row in enumerate(K):
            le(row[x],z**m)
            eq(sum(row),1)
            le(0,min(row))
        info=sum(eta(max(0,p)) for row in K for p in row)/N
        le(avg*binary(1-z),info)
        returns+=sum(log(K[i][i]) for i in range(N))/N>avg*log(z)+1e-10
        # Evaluate logarithms using the spectral expression to avoid
        # cancellation on the smallest heat eigenvalues.
        rate0=[]
        for s,v in enumerate(spectral):
            a=sum(u*x*x*r for u,x,r in zip(expD,v,D))/(N*q[s])
            le(0,a)
            le(a,2*s.bit_count())
            le(a,last[s])
            rate0.append(a)
        last=rate0
        for p,i in zip(P,IB):
            h=H(p)
            price=-fsum(x*log(y) for x,y in zip(p,q))
            le(h-log(Z),price)
            le(price,h+2*t*i)
            prices+=1
        for l in (0.,.2,1.,2.):
            mask=[x<=l+1e-11 for x in D]
            le(sum(mask),exp(t*l)*Z)
            for v in zip(*V):
                le(sum(x*x for x,z0 in zip(v,mask) if z0),exp(t*l)*z**m)
        xc+=1
print('All edge sets through two bits, then examples:',sorted(graphsSeen.items()))
print('Integer lazy-chain cumulative distance comparisons:',counts)
print('Numerical heat and conditional entropy graph/time cases:',xc,'price tests:',prices)
print('Rejected geometric mean estimate, graph/time cases with excess >1e-10:',returns)
u=Fr(2,3)
center=Fr(1,3)+2*u**3/3
end=Fr(1,3)+u/2+u**3/6
gap=center*end**2-((1+u*u)/2)**4
need(gap==Fr(991,8503056))
print('Path plus isolated vertex, exact return product excess:',gap)

# Spectral smoothing and LOCAL estimates at d=2, n=4. Each regular graph
# comes from swapping the two pairs of opposite square edges, preserving degrees.
d=2
n=4
N=1<<n
l=exp(-sqrt(d))
eps=sqrt(N)*exp(-2*n)
B=set((x,y) for x,y,i in edges(n) if i<2)
E=set((x,y) for x,y,i in edges(n))
L=rate(n,E)
checks=0
squares=[{(x,x^i),(x,x^j),(x^i,x^i^j),(x^j,x^i^j)}
        for i,j in combinations((1,2,4,8),2) for x in cube(n) if x&(i|j)==0]
for run in range(18):
    if run:
        allowed=[q for q in squares if len(q&B)==2 and len({x for e0 in q&B for x in e0})==4]
        if not allowed:break
        B=B^rng.choice(allowed)
    R=rate(n,B)
    need(all(R[x][x]==2 for x in cube(n)))
    D,V=eigen(R)
    equal=[int(x<=l) for x in D]
    U=op([z*exp(-2*n*x/l) for z,x in zip(equal,D)],V)
    proj=op(equal,V)
    for f in [(1,)*N]+[tuple(rng.choice((-1,1)) for x in cube(n)) for _ in range(6)]:
        uf=[dot(row,f) for row in U]
        need(max(map(abs,uf))<=1+eps+1e-10)
        g=[a/(1+eps) for a in uf]
        en=sum((f[x]-f[y])**2 for x,y in B)/N
        le(sqrt(sum((u-v)**2 for u,v in zip(f,g))/N),2*eps+sqrt(2*n*en/l))
        for v in [g,[dot(row,f) for row in proj]]:
            M=max(map(abs,v))
            for x,row in enumerate(proj):eq(dot(row,v),v[x])
            le(max(abs(dot(row,v)) for row in R),16*e*(d+1)*l*M)
            Lmax=max(abs(dot(row,v)) for row in L)
            le(Lmax,(2*d+16*e*(d+1)*l)*M)
            for x in cube(n):
                le(sum((v[x]-v[x^(1<<i)])**2 for i in range(n)),8*M*Lmax)
            checks+=1
print('Numerical smoothing/projection and local estimates:',checks)
