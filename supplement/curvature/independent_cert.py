"""Second finite check of the one-price bound. Integer enclosures in nats.
Uses a separate integer calculation.
"""
from fractions import Fraction as F
from math import comb

Q=1<<64

def need(ok,*args):
    if not ok:
        raise AssertionError(args)

def up(n,d):
    return -((-n)//d)

# Truncate 2 atanh(1/3) after 22 positive terms.
tail=F(9,4*45*3**45)
need(Q*tail<1)
L=sum(F(2,(2*j+1)*3**(2*j+1)) for j in range(22))
Llo=Q*L.numerator//L.denominator
Lhi=up(Q*L.numerator,L.denominator)+1

def logpair(n,d):
    need(n>0 and d>0)
    k=n.bit_length()-d.bit_length()
    if k>=0:
        d<<=k
    else:
        n<<=-k
    if n<d:
        n*=2
        k-=1
    need(d<=n<2*d)
    lo,hi=sorted([k*Llo,k*Lhi])
    if n==d:
        return lo,hi
    a=(n-d)*Q
    b=n+d
    x,y=a//b,up(a,b)
    x2,y2=x*x//Q,up(y*y,Q)
    for t in range(1,45,2):
        lo+=2*x//t
        hi+=up(2*y,t)
        x=x*x2//Q
        y=up(y*y2,Q)
    return lo,hi+1

def expupper(a):
    need(0<=a<=1024*Q)
    # Iterate lower terms for exp(a/Q/16384).
    term=acc=Q
    for t in range(1,7):
        term=(term*a)//((Q<<14)*t)
        acc+=term
    y=up(Q*Q,acc)
    for _ in range(14):
        y=up(y*y,Q)
    return y

def tables():
    # Exceptional index zero always carries a zero multiplier.
    lns=[(0,0)]+[logpair(k,1) for k in range(1,1024)]
    fact=[(0,0)]
    for a,b in lns[1:]:
        x,y=fact[-1]
        fact.append((x+a,y+b))
    for n in range(1,1024):
        z=0
        prices=[]
        for d in range(1,n+1):
            b=n-d
            num=4*Q*d*(n-2*d)**2
            den=5*n*n
            wl=n*lns[n][0]-d*lns[d][1]-b*lns[b][1]+num//den
            binom_hi=fact[n][1]-fact[d][0]-fact[b][0]
            z+=expupper(max(0,wl-binom_hi))
            if n<=160:
                prices.append(n*lns[n][1]-d*lns[d][0]-b*lns[b][0]+up(num,den))
        yield n,z,logpair(max(Q,z),Q)[1],prices

def audit():
    best={}
    high={}
    counts=[0,0]
    for n,z,c,prices in tables():
        N=1<<n
        block=int(n>160)
        if high.get(block,(0,0))[0]<z:
            high[block]=(z,n)
        # Change d at fixed r via (1+t) P_(d+1)=(1-t) P_d.
        rs=range((n+1)//2)
        p=[0]*len(rs)
        mass=[0]*len(rs)
        first=[0]*len(rs)
        cubic=[0]*len(rs)
        if prices:
            old=[comb(n-1,r) for r in rs]
            for d,cost in enumerate(prices,1):
                fac=4*comb(n,d)
                nxt=[]
                for r in rs:
                    w=fac*old[r]*old[r]
                    p[r]+=w*cost
                    mass[r]+=w
                    first[r]+=d*w
                    cubic[r]+=d*w*(n-2*d)**2
                    nxt.append(old[r]-(old[r-1]+nxt[-1] if r else 0))
                old=nxt
        u=0
        for r in rs:
            counts[block]+=1
            b=comb(n,r)
            u+=b
            v=4*u*(N-u)
            i=2*(n-r)*b*N
            D=n+2*r*(n-r-1)
            if prices:
                need((mass[r],first[r],cubic[r])==(v,i,i*D),n,r)
                H=p[r]
            elif r==0:
                H=2*Lhi*i-(Q*i)//(5*n)
            else:
                H=2*Lhi*i+up(i*(40*(Q-Llo)*(r+1)*(n-r-1)+4*Q*D),5*n*n)
            margin=4*Llo*i-H-v*(Q+c-logpair(v,N*N)[0])
            need(margin*10000*n>Lhi*i,n,r)
            if block not in best or margin*best[block][1]<best[block][0]*i:
                best[block]=(margin,i,n,r)
    need(counts==[6480,255664])
    for k in range(2):
        z,nz=high[k]
        print('thresholds',counts[k],'peak upper Z, ceil 10^-9',up(z*10**9,Q),'at n',nz)
        a,b,n,r=best[k]
        print('minimum certified margin in bits per influence, floor 10^-9',a*10**9//(b*Lhi),'at n r',n,r)
    print('PASS. Direct margin times 10000 n exceeds ln(2) times influence for all',sum(counts),'representatives.')

if __name__=='__main__':
    audit()
