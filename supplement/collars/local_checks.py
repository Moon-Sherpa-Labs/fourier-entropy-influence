"""Finite checks of the field inequalities, input logarithm and restrictions."""
from field import *

def phi(u):
    z=wd(u)
    return tuple((a*max(0,-log(z)) if z else 0.) for a in u)

def estimates(v,a):
    N=a.N
    le(a.T,2*a.I)
    le(a.L,a.A)
    le(a.A,a.L+a.I)
    le(a.Q,(3+log(2))*a.I+2*a.D+sqrt(8*a.I*(a.I+a.D)))
    if a.I:
        le(a.Q,(9+log(2)+2*log(max(1,a.D/a.I)))*a.I)
    else:eq(a.Q,0)
    u=[tuple(z*sqrt(N/a.W) for z in x) for x in v]
    num=logcost=0.
    qlog=0.
    for x,y,i in edges(a.n):
        w=(wd(u[x])+wd(u[y]))/2
        d=diff(u[x],u[y])
        q=wd(d)/4
        if not q:continue
        pair=dot(d,diff(phi(u[x]),phi(u[y])))/4
        le(q*(-log(w)-log(2)-2),pair)
        num+=pair*2/N
        logcost+=2*q*(-log(w))/N
        qlog+=2*q*log(q/a.i[i])/N
    le(logcost,num+(2+log(2))*a.I)
    le(num,sqrt(8*a.I*(a.I+a.D)))
    le(qlog,2*a.D)
    le(a.Q,a.I+qlog+logcost)
    return logcost

def sections(v,a):
    G=[]
    F=[]
    for b in range(a.N):
        arms=[stats(u) for u in sect(v,b) if any(map(wd,u))]
        def av(attr):
            return fsum(x.W/a.W*getattr(x,attr) for x in arms)
        G.append(av('H')+av('T'))
        F.append(av('H'))
        eq(av('L'),sum(a.l[i] for i in range(a.n) if b&(1<<i)))
        eq(av('I'),sum(a.i[i] for i in range(a.n) if b&(1<<i)))
        eq(av('D'),sum(y*(b&j).bit_count()*((b&j).bit_count()-1) for j,y in enumerate(a.p)))
        eq(G[-1],H(mixed(v,b))-H(list(map(wd,v)))+b.bit_count()*log(2))
    eq(sum(F[1<<i] for i in range(a.n)),a.A)
    for t in (.03,.2,.5,.91,1.):
        def mean(seq):
            return fsum(g*t**b.bit_count()*(1-t)**(a.n-b.bit_count()) for b,g in enumerate(seq))
        def rate(seq):
            return mean([sum(g-seq[b^(1<<i)] for i in range(a.n) if b&(1<<i)) for b,g in enumerate(seq)])
        le(rate(G)-mean(G),t*(2*a.I-a.T))
        le(rate(F)-mean(F),2*t*a.I)
        le(a.H+a.T,mean(G)/t-(2*a.I-a.T)*log(t))
        le(a.H,mean(F)/t-2*a.I*log(t))
        le(mean(F)/t,a.L+(3+log(2))*a.I+2*t*a.D+sqrt(8*a.I*(a.I+t*a.D)))
    return len(F)

def main():
    count=Counter()
    pos=neg=tot=0
    for kind,v in families():
        a=stats(v)
        count[kind]+=1
        l=estimates(v,a)
        pos+=l>1e-10
        neg+=l<-1e-10
        tot+=sections(v,a)
        if kind=='sign':eq(a.L+a.T+a.A,0)
    print('Fields',dict(count),'sections indexed by retained sets',tot,'thinning rates',5)
    print('Input logarithm positive, negative',pos,neg)
    need(pos and neg)
    for n in (0,1,3,6):
        for z in (1,2,5,10,100,1000):
            a=stats([(10000+z*(-1)**x.bit_count(),) for x in cube(n)])
            estimates([(10000+z*(-1)**x.bit_count(),) for x in cube(n)],a)
    print('Additional near-constant tests',24)
if __name__=='__main__':
    main()
