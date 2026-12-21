"""Direct three-row averages and finite concentration bounds, in nats."""
from cutlib import *
from math import expm1, log1p, ceil

K=.5+8+4+5/e

def slope(t,s=0.):
    lo=1.
    hi=1+t
    for _ in range(55):
        m=(lo+hi)/2
        if m*(2*log(m)+s)>t:hi=m
        else:lo=m
    b=2*log(hi)+s
    eq(b*hi,t)
    return b

def raw(w,a,count):
    n=len(w).bit_length()-1
    if not n:return
    s=log(2)
    q=1-a
    norm=sum(w)
    prob=polar(w)
    I=total(w)/norm
    t=log1p(expm1((log(n)-log(log(n)))/n)/a) if n>=3 else .25
    moment=fsum(x*(1-a+a*exp(t))**b.bit_count() for b,x in prob.items())/norm
    if n>=3:le(moment,1+I*(1/log(n)-1/n))
    cnt=[0.,0.,0.]
    cost=[0.,0.,0.]
    moment2=0.
    for P,p,table in cuts(w,a):
        moment2+=p*fsum(x*exp(t*(P&b).bit_count()) for b,x in prob.items())/norm
        for T,(truth,v) in table.items():
            if not truth:continue
            obs=p*sum(truth.values())/norm
            K0=sum(v.values())
            K1=sum(x*Fr(1,2)**j for j,x in v.items())
            K2=sum(truth.values())
            actual=[[0.,0.] for _ in range(3)]
            for b,x in prob.items():
                if T&b!=T:continue
                d=b.bit_count()
                z=(P&b).bit_count()
                for j,y in enumerate((1.,exp(-s*z*(1-d/n)**2),int(2*d>=n or b&~P==T))):
                    actual[j][0]+=y*x
                    actual[j][1]+=z*y*x
            for j,h in enumerate((K0,K1,K2)):
                v,z=actual[j]
                le(h,v)
                cnt[j]+=obs*z/v
                cost[j]+=obs*log(norm/h)
                count['observation rows']+=1
            Z=fsum(x*exp(s*j) for j,x in table[T][1].items())
            le(K0,sqrt(Z*K1))
    eq(moment2,moment)
    for j,r in enumerate([0,s,0]):
        le(t*cnt[j],cost[j]+log(moment))
        if n>=3:le(t*cnt[j],cost[j]+I/log(n))
        le(cnt[j],a*n)
        for x in (1.5,3.,6.,19.):
            bd=(K+slope(x,r))/x+1/expm1(x)
            le(cnt[j],float(a)*I*(n*bd+exp(x)))
            tail=sum(y for b,y in prob.items() if log(norm/y)+r*b.bit_count()>=x)/norm
            le(cnt[j],float(a)*(I*exp(x)+n*tail))
            if count['sign']:le(tail,I*bd)
        count['row checks']+=1
    count['cases']+=1
    return cost,cnt

def bounds(n,j,b):
    # Two-bit sign with uniform Walsh law. Alpha=1/2, s=ln 2.
    # Product reports are i.i.d. on 2m sites. This estimates a lower bound
    # using the variance of -log U, without simulating any of the 2^n words.
    s=log(2)
    L1=[.5*s,.5*s+log(4/3),s][j]
    Z=([s,0,0,0],[s,0,log(4/3),log(4/3)],[s,s,0,0])[j]
    eq(sum(Z)/2,L1)
    m=ceil(b*log(n)/L1)
    var=2*m*fsum((x-L1/2)**2 for x in Z)/4
    r=(n-1).bit_length()
    delta=2.**(-r)
    I=(1-delta)*m+n*delta
    d=n-r-2*m
    need(2*(r+2*m)<n and d>0)
    t=(b+1)/2*log(n)
    event=max(0,1-var/(m*L1-t)**2)
    cost=2*s*(2*m+r)**2/n if j==1 else 0
    shift=s*r*r/n if j==1 else 0
    lower=1/(1+exp(-t+cost+shift)/delta)
    # On that event the unused padding bits are independent of the seed
    # observations. Every fresh parity completion contains all of them.
    estimate=log(n)/n*(1-delta)**2*d/2*lower*event/I
    return round(estimate,6),round(L1/(2*b),6)

if __name__=='__main__':
    c=Counter()
    # The entropy selection estimate in UPPER is specific to signs.
    for _,w,f in laws():
        if f is None:continue
        c['sign']=True
        for a in (Fr(1,4),Fr(1,2)):raw(w,a,c)
    del c['sign']
    print('Dimension comparisons',dict(c))
    for k in range(1,6):
        for a in (Fr(1,2),Fr(1,4)):
            w=weights([-1]+[1]*((1<<k)-1))
            ell=raw(w,a,Counter(sign=True))[0][0]
            q=1-a
            eq(ell/(total(w)/sum(w)),log(2)*(q+2*(1-2/k)*(1-(1-q/2)**k)))
    print('One-point coefficient checks',10)
    print('Row, log2 n, numerical lower bound and its limiting value at b=3/2')
    for j in range(3):
        for h in (24,72,288,720):print(j+1,h,*bounds(1<<h,j,1.5))
