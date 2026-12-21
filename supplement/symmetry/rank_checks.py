"""Direct whole-word comparisons and a separate bit-noise calculation."""
from groups import *
from math import log1p
from decimal import Decimal,localcontext

def ranks(m):
    def same(r):
        return Q(r,2*m-r)+Q(2*(m-r),m*(2*m-r))
    a=[same(r) for r in range(m+1)]
    v=Q(m-1,m)
    q=[Q(1,m)]
    for j in range(1,m+1):
        v*=Q(m-j+1,2*m-j)
        q.append(v)
    need(sum(q)==1)
    for j in range(m+1):
        need(comb(m,j)*a[0]==q[j])
        a=[x-y for y,x in zip(a,a[1:])]
    return q

def direct(m,bits):
    R=1<<bits
    M=R**m
    winners=[min(range(m),key=lambda i:(x//(R**i))%R) for x in range(M)]
    def size(s):
        return sum(bool((s>>(bits*i))&(R-1)) for i in range(m))
    nums=[0]*(m+1)
    for i in range(m):
        for s,value in enumerate(wt([int(j==i) for j in winners])):
            nums[size(s)]+=value*value
    need(sum(nums)==M*M)
    for cap in (Q(0),Q(1,3),Q(1,2),Q(1)):
        lhs=sum(a*cap**i for i,a in enumerate(nums))/M**2
        # Conditional on retained blocks, average the squared winner frequencies.
        rhs=Q(0)
        for mask in range(1<<m):
            keep=sum((R-1)<<(i*bits) for i in range(m) if mask>>i&1)
            denom=M//(1<<keep.bit_count())
            counts=Counter((x&keep,y) for x,y in enumerate(winners))
            h=mask.bit_count()
            rhs+=cap**h*(1-cap)**(m-h)*Q(sum(v*v for v in counts.values()),M*denom)
        need(lhs==rhs)
    return nums

def bit_noise(m,mu,digits,limit):
    # Truncated ranks in [0,1), grouped into 2^digits bins per 1/m at the bottom.
    # The outer ranks use power-of-two m. Integrate upper and lower rectangle steps.
    tau=m.bit_length()-1
    need(m==1<<tau)
    rho=exp(-mu/tau)
    same=(1+rho)/4
    diff=(1-rho)/4
    res=1<<digits
    width=res*limit
    r=tau+digits
    cdf=[[0.]*(width+1) for i in range(width+1)]
    def survival(cost):
        need(0<=cost<m)
        return exp((m-1)*log1p(-cost/m))
    for cost in (0.,.5,1.,2.,8.,16.):
        with localcontext() as ctx:
            ctx.prec=65
            alt=(1-Decimal(cost)/m)**(m-1)
        near(survival(cost),float(alt),'survival')
    upper=lower=0.
    for i in range(width):
        for j in range(width):
            h=(i^j).bit_count()
            mass=m*same**(r-h)*diff**h
            cdf[i+1][j+1]=mass+cdf[i][j+1]+cdf[i+1][j]-cdf[i][j]
            upper+=mass*survival((i+j)/res-cdf[i][j])
            lower+=mass*survival((i+j+2)/res-cdf[i+1][j+1])
    return lower,upper+2*exp(-limit)

if __name__=='__main__':
    print('Continuous full-rank retention. Exact rational differences.')
    for m in (1,2,3,7,16,64,256):
        q=ranks(m)
        print('m',m,'first terms',*('%.6f'%x for x in q[:5]),'mean %.6f'%sum(i*x for i,x in enumerate(q)))
    print('Finite words with deterministic tie-breaking. Group support numerators.')
    for m,bits in ((2,3),(3,3),(4,2),(5,2)):
        print(m,bits,*direct(m,bits))
    print('Independent bit-noise integral. Rounded rectangle bounds with a tail allowance.')
    for mu in (.5,1.,3.):
        z=exp(-mu/2)
        target=z/(2-z)
        for tau in (8,16,32,64):
            low,high=bit_noise(1<<tau,mu,4,8)
            need(0<=low<=high<=1)
            print('mu %.1f log2(m) %d range %.6f %.6f limiting %.6f'%(mu,tau,low,high,target))
    print('PASS. Distinct rank experiments. No finite calculation proves the limit.')
