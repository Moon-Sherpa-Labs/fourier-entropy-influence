"""Exact rational tests of the noisy observation, state variance and derivatives.
Logs, divergence, entropy bounds and nonintegral exponentials use floats.
"""
from common28 import *

def observation(n,p,q,c):
    t=-log(q)
    I=sum(x*size(s) for s,x in p.items())
    W=V=Vdot=R=0.
    B=Bdot=Csum=diag=var=Fr(0)
    bits=[1<<i for i in range(n)]
    mean=Counter()
    second=Counter()
    pair=Counter()
    for y in cube(n):
        row={s:x*q**size(s^y)*(1-q)**(n-size(y)) for s,x in p.items() if s&~y==0}
        m=sum(row.values())
        if not m:continue
        a={s:x/m for s,x in row.items()}
        pi={i:sum(x for s,x in a.items() if i&s) for i in bits}
        # Differentiate the output mass and posterior by finite polynomial sums.
        mp=sum(x*((n-size(y))*q/(1-q)-size(y^s)) for s,x in row.items())
        avg=sum(pi.values())
        for i in bits:
            u=pi[i]
            slope=sum(x*size(s) for s,x in a.items() if i&s)-u*avg
            B+=m*u*(1-u)
            Bdot+=mp*u*(1-u)+m*slope*(1-2*u)
            V+=m*eta(1-u)
            Vdot+=mp*eta(1-u)
            if u!=1:Vdot+=m*slope*(log(1-u)+1)
            for j in bits:
                d=sum(x for s,x in a.items() if s&i and s&j)-u*pi[j]
                if pi[j]==1:
                    need(d==0)
                    c['zero denominators']+=1
                    continue
                Csum+=m*d*d/(1-pi[j])
                if i==j:diag+=m*d*d/(1-pi[j])
        for s,x in row.items():
            W+=x*log(a[s]/p[s])
            R+=x*sum(-pi[j]-log(1-pi[j]) for j in bits if not j&s)
            for i in bits:
                mean[s,i]+=x*pi[i]/p[s]
                second[s,i]+=x*pi[i]**2/p[s]
            for v,r in a.items():pair[s,v]+=x*r
        c['positive outputs']+=1
    need(sum(pair.values())==1 and B==sum(x*size(s&~v) for (s,v),x in pair.items()))
    need(Csum==-Bdot and Csum>=diag>=0)
    need(diag==sum(x*(mean[s,i]-second[s,i]) for s,x in p.items() for i in bits if s&i))
    var=sum(x*(second[s,i]-mean[s,i]**2) for s,x in p.items() for i in bits)
    varmark=sum(x*(second[s,i]-mean[s,i]**2) for s,x in p.items() for i in bits if i&s)
    need(0<=var<=(1-q)*Csum and 0<=varmark<=(1-q)*(Csum-diag))
    need(sum(x*mean[s,i]*(1-mean[s,i]) for s,x in p.items() for i in bits if s&i)==diag+varmark)
    eq(R,V-B)
    le(0,R)
    le(R,-Vdot)
    mi=fsum(x*log(x/(p[s]*p[v])) for (s,v),x in pair.items())
    le(mi+t*B,W)
    loss=fsum(x*hb(mean[s,i]) for s,x in p.items() for i in bits if i&s)
    le(loss,2*log(2)*sqrt(I*Csum))
    if I:le(loss,I*hb(B/I))
    L,U,M=make_bounds(p,n,q)
    le(W,U)
    le(L,W+loss)
    le(L,W+I*log(2-q))
    c['price-law tests']+=1

def binary(n,p,c):
    # This channel admits both false positives and false negatives.
    P,Q=Fr(4,5),Fr(1,5)
    t=P*log(P/Q)+(1-P)*log((1-P)/(1-Q))
    I=sum(x*size(s) for s,x in p.items())
    chi=(P-Q)**2/(Q*(1-Q))
    Hout=0.
    for y in cube(n):
        v=sum(x*P**size(s&y)*(1-P)**size(s&~y)*Q**size(y&~s)*(1-Q)**(n-size(s|y)) for s,x in p.items())
        Hout+=eta(v)
    W=Hout-I*hb(P)-(n-I)*hb(Q)
    L,U,M=make_bounds(p,n,Fr(1,2))
    le(L+(t-log(2)-log1p(chi/2))*I,W)
    le(W,U+I*max(0,t-log(2)))
    c['other channels']+=1

if __name__=='__main__':
    c=Counter()
    for _,w,_ in laws():
        n=len(w).bit_length()-1
        p=square(w)
        for q in (Fr(5,6),Fr(1,3),Fr(1,19)):observation(n,p,q,c)
        binary(n,p,c)
    for n in (1,3,6):
        u=Fr(1,2**(20*n))
        observation(n,{0:1-u,(1<<n)-1:u},Fr(1,2**20),c)
    print('Posterior identities and inequalities',dict(c))
