"""Direct flip sets and Walsh labels, adaptive listed price, tree recursion."""
from common27 import *

def masks(f):
    n=len(f).bit_length()-1
    return [sum(1<<i for i in range(n) if f[x]!=f[x^(1<<i)]) for x in cube(n)]

def pair_match(f,w,cnt):
    n=len(f).bit_length()-1
    d=masks(f)
    n0=len(f)
    for a in cube(n):
        if not 1<=a.bit_count()<=2:continue
        need(sum(x for b,x in polar(w).items() if b&a==a)==n0*sum(u&a==a for u in d))
        cnt['first and second']+=1
    need(n0*sum(u.bit_count()**2 for u in d)==sum(x*b.bit_count()**2 for b,x in enumerate(w)))
    if n==3:
        l=w[-1]
        r=n0*d.count(n0-1)
        cnt['triple '+('equal' if l==r else 'larger' if l>r else 'smaller')]+=1
    cnt['functions']+=1

def paths(w,n,adaptive):
    p=polar(w)
    def walk(q,mask):
        if not mask:
            need(len(q)==1)
            return {next(iter(q)):{}}
        u=sum(q.values())
        costs={i:sum(z for b,z in q.items() if b>>i&1) for i in range(n) if mask>>i&1}
        i=min(costs,key=lambda j:abs(u-2*costs[j])) if adaptive else min(costs)
        ans={}
        for b in range(2):
            t={x:z for x,z in q.items() if x>>i&1==b}
            if not t:continue
            d=walk(t,mask^(1<<i))
            if b:
                for s in d:d[s][i]=log(u/costs[i])
            ans.update(d)
        return ans
    return walk(p,(1<<n)-1)

def check_score(f,w,cnt):
    n=len(f).bit_length()-1
    if n==0:return
    d=sorted(set(masks(f)))
    p=polar(w)
    I=total(w)/sum(w)
    for adaptive in [0,1]:
        h=paths(w,n,adaptive)
        Q=fsum(x*fsum(h[s].values()) for s,x in p.items())/sum(w)
        le(H(w)-I,Q)
        le(Q,H(w))
        for r in [1,2]:
            sets=sorted(set(a|b for a in d for b in (d if r==2 else [0])))
            prices=0.
            mass=Counter()
            listed=Counter()
            for s,x in p.items():
                z,b=max((fsum(y for i,y in h[s].items() if b>>i&1),b) for b in sets)
                prices+=z*x/sum(w)
                for i in range(n):
                    if (s&b)>>i&1:mass[i]+=x
                listed[b]+=x
            m=sum(mass.values())/sum(w)
            upper=fsum(eta(x/sum(w)) for x in mass.values())
            le(prices,upper)
            le(upper,m*log(n/m) if m else 0)
            # Deterministic list of best covered prices given the full label.
            le(prices,H(listed.values())+log(2)*sum(x*b.bit_count() for b,x in listed.items())/sum(w))
            cnt['weighted lists']+=1

def step(f):
    n=len(f)
    return tuple(1 if f[x]+f[y]+f[z]>0 else -1
                 for z in range(n) for y in range(n) for x in range(n))

def direct(f,cnt):
    need(sum(f)==0)
    w=weights(f)
    n=len(f).bit_length()-1
    g=step(f)
    d=masks(g)
    q=weights(g)
    I=Fr(total(w),sum(w))
    need(Fr(total(q),sum(q))==Fr(3,2)*I==Fr(influence(g),len(g)))
    eq(H(q),1.5*H(w)+log(4))
    m=sorted(set(masks(f)))
    ds=sorted(set(d))
    score=0.
    init=fsum(x*max((s&b).bit_count() for b in m)**1.5 for s,x in polar(w).items())/sum(w)
    for S,y in enumerate(q):
        labels=[S>>(j*n)&(len(f)-1) for j in range(3)]
        a=[u for u in labels if u]
        v=prod(Fr(w[u],sum(w)) for u in a)/4 if len(a)%2 else Fr(0)
        need(Fr(y,sum(q))==v)
        if y:
            z=max((S&b).bit_count() for b in ds)
            up=sum(sorted(max((s&b).bit_count() for b in m) for s in a)[-2:])
            need(z<=up)
            if z<S.bit_count():cnt['uncoverable']+=1
            cnt['occupied']+=1
            score+=z**1.5*y/sum(q)
    le(score,.75*(1+sqrt(2))*init)
    cnt['gate comparisons']+=1
    return g

def law(h):
    # For ordinary majority trees, child sign orientation can be reversed
    # without changing the set of pivotal leaves. This attains the top-two sum.
    q={1:Fr(1)}
    for j in range(h):
        s=Counter()
        for x,p in q.items():s[x]+=Fr(3,4)*p
        for (x,p),(y,r),(z,v) in product(q.items(),repeat=3):
            s[x+y+z-min(x,y,z)]+=p*r*v/4
        need(sum(s.values())==1)
        q=dict(s)
        avg=sum(x*p for x,p in q.items())
        a=.75*(1+sqrt(2))
        le(avg,a**((j+1)*2/3))
        print('height, E best matched sites/I',j+1,round(float(avg/Fr(3,2)**(j+1)),8))
        if j<=1:
            f=(1,-1)
            for _ in range(j+1):f=step(f)
            g=weights(f)
            mm=set(masks(f))
            c=Counter()
            for S,z in polar(g).items():
                c[max((S&m).bit_count() for m in mm)]+=Fr(z,sum(g))
            need(c==q)

if __name__=='__main__':
    cnt=Counter()
    for _,w,f in laws():
        if f is None:continue
        pair_match(f,w,cnt)
        check_score(f,w,cnt)
    print('Site/sensitivity comparisons and weighted lists',dict(cnt))
    maj=step((1,-1))
    need(weights(maj)[-1]==16 and 7 not in masks(maj))
    point=(-1,)+(1,)*7
    need(weights(point)[-1]==4 and masks(point).count(7)==1)
    c=Counter()
    for n in [1,2,3]:
        for f in signs(n):
            if not sum(f):direct(f,c)
    print('Balanced seeds through three bits under one more majority',dict(c))
    law(6)
