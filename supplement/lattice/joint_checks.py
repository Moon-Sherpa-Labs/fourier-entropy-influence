"""JOINT using both orders of transforms and explicit section laws."""
from helper import *
from cosine_checks import prices
rng=Random(45299)
cases=rows=active=levels=0
gam=.25-log(3)/6
def check(f,k,extra):
    global cases,rows,active,levels
    T=len(f)
    n=T.bit_length()-1-k
    X,Y=1<<n,1<<k
    a=wht(f)
    full=[[a[S*Y+A]**2 for S in range(X)] for A in range(Y)]
    data=[wht(f[y::Y]) for y in range(Y)]
    controls=[wht(f[x*Y:(x+1)*Y]) for x in range(X)]
    P=[sum(r) for r in zip(*full)]
    U=[sum(r) for r in full]
    need(sum(P)==sum(U)==T*T)
    Ix=total(P)/T**2
    Iy=total(U)/T**2
    eq(Ix+Iy,influence(f)/T)
    v=sum(P[1:])/T**2
    L=log(n)
    g=[0]+[s.bit_count()*min(2*log(s.bit_count()),L-log(s.bit_count())) for s in range(1,X)]
    marg=Z=0
    for S,N in enumerate(P):
        b=[t[S] for t in data]
        need(wht(b)==a[S*Y:(S+1)*Y])
        need(sum(x*x for x in b)*Y==N)
        if not N or not S: continue
        Zs=sum(max(0,eta((x/X)**2)-(x/X)**2*g[S]) for x in b)/Y
        Z+=Zs
        loss=log(T*T/N)-g[S]
        m=sum(full[A][S]*max(0,loss-3*A.bit_count()) for A in range(Y))/T**2
        marg+=m
        if not extra: continue
        # For each truncation, test the fourth moment by integers.
        for j in range(k+1):
            h=[a[S*Y+A] if A.bit_count()<=j else 0 for A in range(Y)]
            hv=wht(h)
            need(sum(t**4 for t in hv)<=Y*sum(3**A.bit_count()*t*t for A,t in enumerate(h))**2)
            for t in (3*j+.125,3*j+2.875):
                high=[x if x*x*Y>N*exp(t) else 0 for x in b]
                ph=wht(high)
                le(sum(ph[A]**2 for A in range(Y) if A.bit_count()<=j)/N,exp(-2*gam*t))
                le(sum(t0*t0 for t0 in h)/N,1-sum(z*z for z in high)*Y/N+2*exp(-gam*t))
                levels+=1
        le(m,Zs+2/gam*N/T**2)
    le(Z,20*Ix)
    le(marg,Z+2/gam*v)
    joint=positive=bad_mass=bad_entropy=0
    eps=.125
    for A,N in enumerate(U):
        if not N: continue
        row=full[A]
        mu=N/T**2
        need([a[S*Y+A] for S in range(X)]==wht([u[A] for u in controls]))
        wa=total(row)/N
        degree=A.bit_count()
        h=H(row)
        res=sum(x*max(0,log(N/x)-g[S]-3*degree) for S,x in enumerate(row) if x)/T**2
        joint+=res
        c=mu*max(0,h-2/3*L*wa-3*degree)
        le(c,res)
        positive+=c
        rows+=1
        active+=c>1e-10
        if L>=4.5 and wa+degree>0 and h>=(2/3+eps)*L*(wa+degree):
            bad_mass+=mu*(wa+degree)
            bad_entropy+=mu*h
        if A==Y-1 and k and extra:
            u=[q[A] for q in controls]
            s,t=edge(u)
            need(4*total(row)==s*X)
            W=mu*wa
            J=t/(2*T)
            le(J,Ix)
            x=fsum(r*S.bit_count()*log(S.bit_count()) for S,r in enumerate(row) if S)
            prices(mu,W,J,h,x/total(row) if W else 0,k,n)
    le(joint,marg+v*(1+1/e))
    le(positive,joint)
    le(joint,53*Ix)
    if L>=4.5:
        le(eps*L*bad_mass,53*Ix)
        le(bad_entropy,53*(2/3+eps)/eps*Ix)
    cases+=1
for m in range(1,4):
    for f in signs(m):
        for M in range((1<<m)-1):
            g=[0]*(1<<m)
            k=M.bit_count()
            for x,t in enumerate(f):
                g[(pick(x,((1<<m)-1)^M)<<k)+pick(x,M)]=t
            check(g,k,True)
print('All signs with all nonempty data subsets, dimensions 1..3',cases)
need(cases==4+3*16+7*256)
small=cases
for f in signs(4):
    check(f,2,False)
need(cases-small==65536)
print('Additional signs in fixed split 2+2',cases-small)
for m in range(4,11):
    for i in range(12):
        k=rng.randrange(m)
        f=[rng.choice((-1,1)) for j in cube(m)]
        check(f,k,True)
for k in range(1,5):
    # Address: n=2^k data bits. Every row is uniform on data singletons.
    n=1<<k
    if n<=8:
        check([(-1)**((x>>y)&1) for x in cube(n) for y in cube(k)],k,True)
print('Total cases',cases,'positive rows',rows,'positive row losses',active,'projection tests',levels)
# The many-row condition is tested algebraically on symbolic address examples.
for k in (7,16,32,64,100,150):
    n=1<<k
    L=k*log(2)
    eps=.125
    b=[i for i in range(k+1) if L>=(2/3+eps)*L*(1+i)]
    need(b==[0])
    le(L*eps/n,53)
    le(L/n,53*(2/3+eps)/eps)
    le(sum(comb(k,i)*max(0,L-3*i) for i in range(k+1))/n,53)
    le(sum(comb(k,i)*max(0,L/3-3*i) for i in range(k+1))/n,53)
need(100*Fr(2,3)>53)
print('Address laws k=7,16,32,64,100,150 tested from counts. k=100 violates (1) with control cost omitted.')
print('Integer moments and transforms. Entropies and projection inequalities numerical.')
