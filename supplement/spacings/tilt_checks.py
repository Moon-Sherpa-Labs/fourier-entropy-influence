"""Mask normalization, budget optimization, independent branch and pressure checks."""
from cutlib import *
from budget_checks import optimum, tilted

def general(w,a,count):
    n=len(w).bit_length()-1
    N=sum(w)
    I=Fr(total(w),N)
    q=1-a
    rows=observe(w,a)
    exact=Fr(0)
    v_by_t=defaultdict(Fr)
    su=defaultdict(Fr)
    j=0.
    for P,p,table in cuts(w,a):
        for T,(t,v) in table.items():
            if not t:continue
            r=p*sum(t.values())/N
            v_by_t[T]+=r
            j+=r*log(N/sum(t.values()))
            exact+=r*Fr(sum(k*x for k,x in v.items()),sum(v.values()))
            for x,y in polar(w).items():
                if x&(len(w)-1-P)==T:
                    for i in range(n):
                        if (x&P)>>i&1:su[T,i]+=p*y/N
    counts=Fr(0)
    for T,r in v_by_t.items():
        law={s:x for s,x in polar(w).items() if s&T==T}
        for i in range(n):
            if T>>i&1:continue
            avg_index=Fr(sum(x for s,x in law.items() if s>>i&1),sum(law.values()))
            counts+=avg_index*(a*r+q*su[T,i])
    need(exact==counts and counts<=a*(1+q*n)*I)
    eq(exact,tilted(rows,0)[2])
    count['derivatives']+=1
    for b in (a,1+a,10+a):
        x=b/(b+q)
        c=a*(1-x)/q
        s=-log(x)
        norm=Fr(0)
        ell=0.
        for P,p,table in cuts(w,a):
            for T,(t,v) in table.items():
                ref=sum((y*x**k for k,y in v.items()),Fr(0))/N
                norm+=p*c**T.bit_count()*ref
                if t:
                    ell+=p*sum(t.values())/N*log(1/ref)
                    count['weighted observations']+=1
        need(norm==1)
        eq(ell,tilted(rows,s)[1]+fsum(r*log(N/sum(v.values())) for r,v,k in rows))
        le(j+q*I*log(c),ell)
        le(ell,j+s*a*I)
        A=(q+b)*log(q+b)-b*log(b)-q*log(a)
        eq(A,s*b-q*log(c))
        le(A,(q+b)*log(1/a))
        cost,_=optimum(rows,b*I)
        h0=fsum(r*log(N/sum(v.values())) for r,v,k in rows)
        le(j-h0-A*I,cost)
        count['normalizations']+=1

def tiny(f,m,pad,r,count):
    # Independent construction on the input cube. Vary selector length too.
    n=len(f).bit_length()-1
    N=n*m+pad+1
    mask=(1<<N)-1
    R=1<<r
    a=Fr(1,R)
    g=[par(x) if x>>N==0 else prod(f[x>>(j*n)&(len(f)-1)] for j in range(m))
       for x in cube(N+r)]
    w=weights(g)
    I=Fr(influence(f),len(f))
    need(Fr(influence(g),len(g))==Fr(total(w),sum(w))==(1-a)*m*I+a*(N+r))
    need(Fr(w[-1],sum(w))==a*a)
    p=weights(f)
    for b,y in enumerate(w):
        sel=b>>N
        u=b&mask
        if u==mask:
            prob=a*a
        elif u>=1<<(n*m):
            prob=0
        else:
            prob=((1-a)**2 if not sel else a*a)*prod(
                Fr(p[u>>(j*n)&(len(f)-1)],sum(p)) for j in range(m))
        need(Fr(y,sum(w))==prob)
        count['labels']+=1
    # On typical main component observations sum over the selectors separately.
    # Independent rational transforms for two tilt values, zero included.
    if len(w)>1024:return
    for P in cube(N+r):
        active=(1<<(n*m))-1
        if P&active:continue
        for T in (0,active):
            for x in (Fr(1),Fr(2,3)):
                U=prod(Fr(sum(y for S,y in polar(p).items()
                                  if (S&(T>>(i*n)))==(T>>(i*n)&(len(p)-1))),sum(p))
                       for i in range(m))
                h=(P>>N).bit_count()
                E=(1+x)**h*2**(r-h)
                v=U*((1-a)**2+a*a*(E-1))+a*a*x**(P&mask).bit_count()*E
                direct=sum((y*x**(P&b).bit_count() for b,y in polar(w).items() if b&T==T),Fr(0))/sum(w)
                need(v==direct)
                need((1-a)**2*U<=v<=U+a*x**((P&((1<<(N-1))-1))>>(n*m)).bit_count())
                count['switch masses']+=1

def large(m):
    # Seed with flat spectrum on two sites. Use a=1/2. Given the main
    # component the report count t ~ Bin(2m,1/4). Fresh parity contains all
    # unused sites. Bound the reference mean using just those sites.
    r=((m+1)**4-1).bit_length()
    R=1<<r
    d=Fr(1,R)
    a=(1-d)**2
    I=(1-d)*m+d*(2*m+m*m+1+r)
    pm=3**(2*m)
    tot=4**(2*m)
    val=0.
    for t in range(2*m+1):
        val+=pm/tot*(2**t/(2**t+R-1))
        if t<2*m:
            pm,res=divmod(pm*(2*m-t),3*(t+1))
            need(not res)
    need(pm==1)
    slope=float(a*m*m/2/I)*val
    b=m**.5
    s=8*log(2)/m
    # The large-mask event has probability at least 1-4/m^2.
    low=float(a)*((1-4/m**2)*.5*m*log(2)-log(2))-2*r*log(2)
    lower=low/float(I)-b*s
    upper=(float(a)*m*.5*log(2)+eta(float(a))+eta(float(1-a))
           +float(1-a)*(2*m+m*m+1+r)*log(2))/float(I)
    le(lower,upper)
    print(m,round(slope,6),round(max(0.,lower),6),round(upper,6))

if __name__=='__main__':
    cc=Counter()
    for _,w,f in laws():
        for a in (Fr(1,4),Fr(2,3)):general(w,a,cc)
    print('General budgets',dict(cc))
    c=Counter()
    for f in [(1,-1),(-1,1,1,1),(-1,1,1,1,1,1,1,1),(1,1)]:
        for m,pad,r in ((1,1,4),(1,0,2),(2,1,2),(2,4,7)):
            if m==1 or pad<4 or len(f)==2:tiny(f,m,pad,r,c)
    print('Switched signs',dict(c))
    print('m, lower estimate for reference hits/I, lower and upper estimates for R_sqrt(m)/I')
    for m in (8,32,64,256,1024,4096):large(m)
