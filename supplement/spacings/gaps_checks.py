"""Direct order average, beta moments, and a fixed-order failure."""
from common27 import *

def ratio(k,j,a):
    return Fr(comb(k+a-1,a),comb(k+j+a-1,a))

def sums():
    out=Counter()
    for k in range(1,15):
        for b in range(1,14):
            for a in (k+b,k+b+2):
                # The integral of t^(k+b-1)(1-t)^(a-b-1) by direct expansion.
                s=sum(Fr((-1)**i*comb(a-b-1,i),k+b+i) for i in range(a-b))
                exact=s*factorial(k+a-1)/factorial(k-1)/factorial(a-1)
                need(exact==Fr(comb(k+b-1,b),comb(a-1,b)))
                if a==k+b:need(exact==1)
                val=Fr(0)
                for j in range(b,b+40):
                    val+=comb(j-1,b-1)*ratio(k,j,a)
                    need(val<exact)
                    out['partial']+=1
                out['integrals']+=1
    print('Exact beta comparisons',dict(out))

def order(w,counts):
    n=len(w).bit_length()-1
    law=polar(w)
    costs=defaultdict(float)
    loose=defaultdict(Fr)
    # For fixed ordering integrate only the exponential of the arrival-time ratio,
    # using the ranks in the full n-site order, not just the positive reports.
    for perm in permutations(range(n)):
        leq=[0]
        for j in perm:leq.append(leq[-1]|(1<<j))
        for k in range(1,n):
            for b in range(1,n-k+1):
                seen=set()
                for s in law:
                    sites=[i for i,j in enumerate(perm,1) if s&(1<<j)]
                    if len(sites)<k+b:continue
                    a,z=sites[k-1],sites[k+b-1]
                    P,J=leq[a],leq[z]^leq[a]
                    A,T=s&P,s&J
                    if (A,T) in seen:continue
                    seen.add((A,T))
                    q=sum(t for l,t in law.items() if l&P==A and l&J==T)
                    v=sum(t for l,t in law.items() if l&P==A and l&T==T)
                    need(q>0 and q<=v)
                    costs[k,b]+=q*log(v/q)
                    loose[k,b]+=v*ratio(a,z-a,k+b)
                    counts['positive outcomes']+=1
    for (k,b),v in costs.items():
        d=factorial(n)*sum(t for s,t in law.items() if s.bit_count()>=k+b)
        need(loose[k,b]<=d)
        le(v,d*(k+b)*fsum(1/x for x in range(k,k+b)))
        counts['rank comparisons']+=1
    counts['laws']+=1

def failures():
    # Decreasing step sizes. Direct probability of hitting each possible future site.
    for h in range(2,12):
        cost=0.
        for i in range(h):
            L=2**(h-i)
            current=[Fr(1)]
            future=[Fr(0)]*(L+1)
            for j in range(i,h):
                # Convolution with a discrete uniform jump, using an exact rolling sum.
                width=2**(h-j)
                nex=[Fr(0)]*(len(current)+width)
                partial=0
                for x in range(1,len(nex)):
                    if x<=len(current):partial+=current[x-1]
                    if x>width:partial-=current[x-width-1]
                    nex[x]=partial/width
                need(sum(nex)==1)
                for x in range(1,L+1):future[x]+=nex[x]
                current=nex
            need(all(L*future[x]>=1 for x in range(1,L+1)))
            need(all(L*future[x]>=Fr(h-i+1,2) for x in range(3*L//4+1,L+1)))
            cost+=fsum(log(L*z) for z in future[1:])/L
        le(h/8*log((h/2+1)/2),cost)
        if h in [2,4,8,11]:
            print('Fixed order d, total single-gap cost/I',h+1,round(cost/(h+1),7))
    for N in [8,16,64,256,1024]:
        w=Fr(N-1,N*comb(N,2))
        fixed=(comb(N,2)-1)*w*log(1+Fr(1,N)/w)
        if N in [8,1024]:print('No earlier anchor, N and first-pair loss',N,round(fixed,7))

if __name__=='__main__':
    sums()
    c=Counter()
    for _,w,_ in laws():order(w,c)
    print('All orders for each small law',dict(c))
    failures()
