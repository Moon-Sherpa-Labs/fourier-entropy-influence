"""Compare actual entropy with the sum of actual cut entropies.
Integer intervals in nats. Exhaustive up to output complement at n<=17.
"""
import sys
from pathlib import Path
from functools import lru_cache
from independent_cert import Q,Llo,Lhi,logpair,need,comb,up
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'sampling'))
from common import wht, influence

def layers(n):
    # Row j sums character values over the layer of weight j.
    return [[sum((-1)**s*comb(d,s)*comb(n-d,j-s)
                 for s in range(max(0,j-n+d),min(d,j)+1)) for d in range(n+1)]
            for j in range(n+1)]

def tally(n):
    N=1<<n
    B=[comb(n,i) for i in range(n+1)]
    K=layers(n)
    def table(k):
        return [sum(t*(-1)**(k>>a&1) for a,t in enumerate(v)) for v in zip(*K)]
    @lru_cache(None)
    def h(x):
        if not x or x==N:
            return 0,0
        lo,hi=logpair(N,x)
        return 2*x*x*lo,2*x*x*hi

    def sums(vals):
        lo=hi=mass=first=0
        for d,(v,b) in enumerate(zip(vals,B)):
            l,r=h(abs(v))
            lo+=b*l
            hi+=b*r
            mass+=b*v*v
            first+=b*v*v*d
        need(mass==N*N)
        return lo,hi,first

    cuts=[sums(table((2<<j)-1)) for j in range(n)]
    total=eq=pos=neg=tie=0
    patterns=[]
    for word in range(N):
        profile=word<<1  # always + at the bottom. One sign per complement pair.
        flags=(profile^word)&(N-1)
        total+=1
        lo,hi,i=sums(table(profile))
        need(i==N*2*sum((n-j)*B[j] for j in range(n) if flags>>j&1))
        if flags.bit_count()<=1:
            eq+=1
            continue
        for j,(cl,ch,ci) in enumerate(cuts):
            if flags>>j&1:
                lo-=ch
                hi-=cl
                i-=ci
        need(i==0)
        if lo>0:
            patterns.append((profile,flags,lo,hi))
            pos+=1
        elif hi<0:
            neg+=1
        else:
            tie+=1
    print('n',n,'total',total,'trivial',eq,'less',neg,'greater',pos,'interval overlaps',tie)
    if patterns:
        for pr,fl,lo,hi in patterns:
            print('  negative weight mask',pr,'transition mask',fl,'gap in 10^-9 nats',
                  lo*10**9//(N*N*Q),up(hi*10**9,N*N*Q))
    return patterns, tie

def witness(n,r):
    N=1<<n
    hs=[]
    K=layers(n)
    for flag in (1,1<<r,1+(1<<r)):
        vals=[1]
        for j in range(n):
            vals.append(-vals[-1] if flag>>j&1 else vals[-1])
        g=[vals[x.bit_count()] for x in range(N)]
        raw=wht(g)
        shell=[sum(z*v for z,v in zip(vals,col)) for col in zip(*K)]
        need(all(raw[x]==shell[x.bit_count()] for x in range(N)))
        i=influence(g)
        need(N*i==sum(x.bit_count()*u*u for x,u in enumerate(raw)))
        lo=hi=0
        for d,x in enumerate(shell):
            if x:
                a,b=logpair(N,abs(x))
                w=2*comb(n,d)*x*x
                lo+=a*w
                hi+=b*w
        hs.append((lo,hi,i))
        print('direct flag',flag,'flip count',i,'integer Walsh',shell)
        print('  H in units of 10^-9 bits',10**9*lo//(N*N*Lhi),up(10**9*hi,N*N*Llo))
    need(hs[2][2]==hs[1][2]+hs[0][2])
    lo=hs[2][0]-hs[1][1]-hs[0][1]
    hi=hs[2][1]-hs[1][0]-hs[0][0]
    need(lo>0)
    print('n',n,'r',r,'gap in units of 10^-9 bits',10**9*lo//(N*N*Lhi),up(10**9*hi,N*N*Llo))

if __name__=='__main__':
    first=None
    for n in range(1,18):
        p,t=tally(n)
        if p and first is None:
            pr,fl,*_=p[0]
            first=n,pr,fl
    print('first certified failure n, profile, transitions',first)
    need(first==(14,2046,1025))
    witness(14,10)
    witness(17,6)
    print('PASS. Integer enclosures and direct spectral reconstruction. Trivial means at most one transition.')
