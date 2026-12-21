"""RANGE, clipped integer bounds and failures. The log tests are numerical."""
from helper import *
rng=Random(623087)
def kl(t,u):
    return sum(x*log(x/y) for x,y in ((t,u),(1-t,1-u)) if x)
def G(d):
    return -4*d*sum(log1p(-.5/k) for k in range(1,d))
def stats(c,lam,M):
    p=[x*x for x in c]
    r=[b*t for b,t in zip(p,lam)]
    n=len(p).bit_length()-1
    ix=[1<<j for j in range(n)]
    W=total(p)
    Z=sum(r[i]*r[j] for i in ix for j in ix if i!=j)
    Hs=sum(map(eta,r))
    P=-4*total([b*eta(t) for b,t in zip(p,lam)])
    J=W-sum(p[1:])
    gs=sum(t*G(i.bit_count()) for i,t in enumerate(r))
    F=Hs-P-Z/2-8*J-gs-total(r)*log(4*M*M)-5*W/e
    le(F,0)
    return Hs,P,Z,J,W,gs,F
def chain(z,M,pick):
    N=len(z)
    n=N.bit_length()-1
    c=[x/(N*M) for x in wht(z)]
    lam=[0]+[(rng.randrange(9)/8 if pick else rng.randrange(2)) for _ in z[1:]]
    base=stats(c,lam,M)
    delta=[(n-1)*a for a in base]
    h=psi=cost=charge=0
    q2=sum(a*a for i,a in enumerate(c) if i.bit_count()>=2)
    if not n: return
    for j in range(n):
        b=1<<j
        lo=[i for i in range(N) if not i&b]
        child=[0]
        for i in lo[1:]:
            x,y=c[i]**2,c[i+b]**2
            w=x+y
            r=x*lam[i]+y*lam[i+b]
            child.append(r/w if w else 0)
            if not r: continue
            k=i.bit_count()
            u=y/w
            t=y*lam[i+b]/r
            v=.5+abs(c[i]*c[i+b])/w
            h+=r*(eta(t)+eta(1-t))
            psi+=r*(log(2)-eta(v)-eta(1-v))
            cost+=4*k*r*kl(t,u)
            charge+=r*t*(-4*k*log1p(-.5/k))
        for s in (0,1):
            vals=[z[i+s*b] for i in lo]
            c2=[x/(N//2*M) for x in wht(vals)]
            for a,i in zip(c2,lo): eq(a,c[i]+(1-2*s)*c[i+b])
            sub=stats(c2,child,M)
            delta=[x-y/2 for x,y in zip(delta,sub)]
    Hs,P,Z,J,W,gs,F=delta
    rem=sum(eta(t*a*a) for i,(a,t) in enumerate(zip(c,lam)) if i.bit_count()>=2)
    eq(Hs,h+psi-rem)
    eq(P,cost)
    le(psi-cost,charge)
    le(h-rem,(1+log(2))*q2+base[2]/2)
    le(base[2]-12*q2,Z)
    eq(J,q2)
    eq(W,0)
    eq(gs,charge)
    le(F,0)
def check(z,full):
    N=len(z)
    n=N.bit_length()-1
    M=max(1,max(map(abs,z)))
    a=wht(z)
    p=[(x/N)**2 for x in a]
    W=total(p)
    ss,tt=edge(z)
    need(4*total([x*x for x in a])==ss*N)
    need(sum(x*x for x in a)==N*sum(x*x for x in z))
    le(eta(p[0]),2*sum(p[1:]))
    def selected(scale,B):
        err=mass=0
        for i,x in enumerate(p[1:],1):
            if not x: continue
            d=i.bit_count()
            t=x/(scale*scale)
            gap=-log(t)-2*d*log(d)-(d-1)*log(B*B)
            if gap>0:
                mass+=d*t
                err+=t*gap
        return err,mass
    err,_=selected(1,M)
    le(err,16*W)
    diffs=[abs(x-z[i^(1<<j)])/2 for j in range(n) for i,x in enumerate(z)]
    # Verify the real formula both below and above unit height.
    for scale in (M*2,1):
        B=M/scale
        err,mass=selected(scale,B)
        extra=sum(eta((x/M)**2) for x in diffs)/N*B**2
        le(err,(.5+8+4+5/e)*W/(scale*scale)+extra-mass*log(B*B))
        if W:
            le(extra,2*W/(scale*scale)*log(M*tt/(2*N*W)))
    if full:
        chain(z,M,True)
        chain(z,M,False)
    if n<2 or not W: return
    bias=round(Fr(sum(z),N))
    le(sum((x-bias)**2 for x in z),2*W*N)
    eps=.1
    M=floor(n**((1-3*eps)/2))
    u=[max(-M,min(M,x-bias)) for x in z]
    r=[x-bias-y for x,y in zip(z,u)]
    P=weights(u)
    WU=total(P)/N**2
    need(total(P)<=total([t*v for t,v in zip(wht(u),a)]))
    need(sum(t*t for t in r)<=2*W*N)
    need(edge(r)[0]+edge(u)[0]<=ss)
    L=log(n)
    gam=[i for i,x in enumerate(p) if i and x and -log(x)>=(1-eps)*L*i.bit_count()]
    E=[i for i in gam if i.bit_count()<=n**(eps/4) and P[i]<=n**(eps/2)*p[i]*N*N]
    for i in E:
        v=P[i]/N**2
        d=i.bit_count()
        if v: le(eps*L*d,-log(v)-2*d*log(d)-(d-1)*log(M*M))
    c=sum(t*t for t in r)/N
    le(sum(p[i] for i in gam),(sqrt(c)+sqrt(16*WU/(eps*L)))**2+2*n**(-eps/4)*W)
    if c:
        pr=sum(t!=0 for t in r)/N
        ent=eta(c)-sum(eta(t*t) for t in r)/N
        le(c*log(M*M/(2*W)),c*log(1/pr))
        le(c*log(1/pr),ent)
        le(ent,edge(r)[0]/(2*N))
    for group in (gam,list(range(1,N))):
        b=sum(p[i] for i in group)
        w=sum(p[i]*i.bit_count() for i in group)
        if b: le(sum(eta(p[i]) for i in group),w*log(e*n*b/w)+eta(b))

sign_count=grid_count=extra_count=chain_count=0
for n in range(5):
    for z in signs(n):
        check(z,n<=3)
        chain_count+=2*(n<=3)
        sign_count+=1
for n,M in [(2,2),(3,1)]:
    for z in product(range(-M,M+1),repeat=1<<n):
        check(z,True)
        chain_count+=2
        grid_count+=1
for n in range(1,9):
    for _ in range(16):
        M=rng.choice([3,9,20,64])
        check([rng.randint(-M,M) for i in cube(n)],True)
        extra_count+=1
        chain_count+=2
print('Integer signs through four bits incl. constants',sign_count)
print('Ternary (n=3), five values (n=2)',grid_count,'samples',extra_count)
print('Restriction recurrences tested with selections',chain_count)
print('Exact Parseval, directed jumps and clipped energy inner products. Other comparisons numerical.')
need(Fr(1,2)+8+4+2*Fr(694,1000)+5/Fr(27,10)<16)
# Failure of dropping either spacing or the edge term.
need(2*13*Fr(2,3)>16)
print('Real counterexample to spacing-free 16W claim. z=2^(-13)*x has T+/W=26 ln2 >16.')
