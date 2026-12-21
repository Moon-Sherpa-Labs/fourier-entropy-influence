"""Integer certificate for ONE common price in the symmetric sign argument."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'capped'))
from radial_cert import log_bound, ceildiv, c_hi, S, need
from math import comb

R=1<<74
def exp_upper(u,v,k=23):
    # e^(-u/v) <= (1+u/(v 2^k))^(-2^k)
    d=v<<k
    upper=ceildiv(R*d,d+u)
    for _ in range(k):
        upper=ceildiv(upper*upper,R)
    return upper

def table(n):
    # upper bound on R times the normalizer, and on S times W in bits
    Z=0
    small=n<=160
    den=n**n
    r=n*n
    c=1
    prices=[]
    for d in range(1,n+1):
        c,s=divmod(c*(n-d+1),d)
        need(s==0)
        prod=d**d*(n-d)**(n-d)
        u=4*d*(n-2*d)**2
        v=5*r
        Z+=c*prod*exp_upper(u,v)
        if small:
            prices.append(log_bound(den,prod,True)+ceildiv(c_hi*u,v))
    return max(R,ceildiv(Z,den)),prices

def margins(n):
    N=1<<n
    m=(n+1)//2
    Z,prices=table(n)
    C=log_bound(Z,R,True)
    costs=[0]*m
    vs=[0]*m
    Is=[0]*m
    third=[0]*m
    if prices:
        for d,price in enumerate(prices,1):
            b=4*comb(n,d)
            y0,y=0,1
            for r in range(m):
                t=b*y*y
                vs[r]+=t
                Is[r]+=d*t
                third[r]+=d*t*(n-2*d)**2
                costs[r]+=price*t
                q,h=divmod((n+1-2*d)*y-(n-r)*y0,r+1)
                need(h==0)
                y0,y=y,q
    c=1
    u=0
    for r in range(m):
        u+=c
        v=4*u*(N-u)
        i=2*(n-r)*c*N
        D=n+2*r*(n-1-r)
        if prices:
            need(v==vs[r] and i==Is[r] and third[r]==i*D)
            price=costs[r]
        elif not r:
            # 2 ln 2 - 1/(5n), using 1/ln 2 >= 1.
            price=2*S*i-S*i//(5*n)
        else:
            num=40*(c_hi-S)*(r+1)*(n-r-1)+4*c_hi*D
            price=2*S*i+ceildiv(i*num,5*n*n)
        margin=4*i*S-price-v*(c_hi+C-log_bound(v,N*N))
        yield r,margin,i*S,Z
        c,h=divmod(c*(n-r),r+1)
        need(h==0)

if __name__=='__main__':
    count=0
    for lo,hi in ((1,160),(161,1023)):
        least=None
        worstZ=0
        cnt=0
        for n in range(lo,hi+1):
            for r,u,v,Z in margins(n):
                need(u>0,n,r,u,v)
                if not least or u*least[1]<v*least[0]:
                    least=(u,v,n,r)
                if Z>worstZ:
                    worstZ=Z; worstn=n
                cnt+=1
        count+=cnt
        u,v,n,r=least
        print('range',lo,hi,'representatives',cnt)
        print('largest upper Z in units of 2^-74',worstZ,'n',worstn)
        print('least certified margin per influence, floor in 10^-9 bits',10**9*u//v,'at n r',n,r)
    need(count==262144)
    print('PASS. One cost at every transition, 262144 strict integer tests, no switch.')
