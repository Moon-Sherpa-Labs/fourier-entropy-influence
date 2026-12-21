"""Exact fibers on separated balls, plus size calculations. No giant cube construction."""
from common28 import *

def test(r,c):
    # Toy geometry M=1, centers span the all-ones vector, distance >4.
    N=1<<r
    C={0,N-1}
    disk=[x for x in cube(r) if min(size(x),r-size(x))==1]
    need(len(disk)==2*r)
    wc=wht([int(x in C) for x in cube(r)])
    need(all(a==2*int(size(t)%2==0) for t,a in enumerate(wc)))
    for y in range(1<<len(disk)):
        E=C|{x for j,x in enumerate(disk) if y>>j&1}
        k=len(E)
        h=[1-2*(x in E) for x in cube(r)]
        w=weights(h)
        deg=[sum(h[x]!=h[x^(1<<i)] for i in range(r)) for x in cube(r)]
        e0=sum(x^(1<<i) in E for x in E for i in range(r))
        need(e0%2==0 and e0//2<=k)
        need(sum(deg)==2*(r*k-e0))
        need(N*sum(deg)==total(w))
        need(total(w)>=N*2*k*(r-2))
        need(sum(w[1:])==4*k*(N-k))
        need(sum(x>=r-1 for x in deg)>=2)
        for p in (1,2,4,11):
            moment=sum(size(t)**p*z for t,z in enumerate(w))
            need(2**p*moment>=4*k*(N-k)*(r-2)**p)
            c['degree moments']+=1
        c['completions']+=1
    rng=Random(r*63)
    for it in range(12):
        f=[]
        ws=Counter()
        for a in cube(2):
            h=[par(a)*(-1 if x in C or x in disk and rng.randrange(2) else 1) for x in cube(r)]
            f.extend(h)
            for s,z in enumerate(weights(h)):ws[s]+=z
        q=weights(f)
        for t in cube(r):
            need(sum(q[t::N])==4*ws[t])
            c['projection equalities']+=1
        for p in (1,3,6):
            need(sum(size(s)**p*x for s,x in enumerate(q))>=
                 4*sum(size(t)**p*x for t,x in ws.items()))
        c['mixed inputs']+=1

def scales():
    print('log2 d, r/(d ln d), l/r, ln(delta V) upper, norm factors at p=floor(d/ln d)')
    for h in (34,50,80,144):
        d=1<<h
        M=1<<(h//2)
        w=M*log(d)
        z=M*log(d)**.875
        # Scale diagnostics only. Transcendental functions and floor via float.
        r=int(20*M*(w-z))
        l=ceil(8*M*log(r,2))
        p=int(d/log(d))
        err=log(2*M)+2*M*log(r)-l*log(2)
        need(4*M<r and l/r<.25)
        need(log(4*M)+4*M*log(r)-l*log(2)<-log(2))
        need((l+1)*log(2)-2*l<-log(2) and err<-log(d)**1.5)
        print(h,round(r/(d*log(d)),5),format(l/r,'.3g'),format(err,'.3g'),
              round(exp(-l*log(2)/p),7),round(exp((2-l)*log(2)/p),7))

if __name__=='__main__':
    c=Counter()
    for r in (5,6):test(r,c)
    print('Separated toy balls',dict(c))
    scales()
