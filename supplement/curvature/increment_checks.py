"""Periodic symmetric signs. Direct cyclic polynomial and integer entropy bounds."""
from independent_cert import need,up,comb
from math import log,sqrt
from functools import lru_cache

def cyclic(n,s):
    a=[1]+[0]*7
    vals=[a]
    for _ in range(n):
        a=[u+s*v for u,v in zip(a,a[-1:]+a[:-1])]
        vals.append(a)
    return vals

def signs(n):
    N=1<<n
    pl=cyclic(n,1)
    mi=cyclic(n,-1)
    return [(N if d==0 else 0)-2*sum(mi[d][j]*pl[n-d][(4-j)%8] for j in range(8)) for d in range(n+1)]

def price(n):
    # Use a separate positive series enclosure and n+40 guard bits.
    N=1<<n
    Q=1<<(n+40)
    J=(n+46)//3
    need(9*Q<4*(2*J+1)*3**(2*J+1))
    @lru_cache(None)
    def at(a,b):
        need(0<=3*a<=b)
        w=z=0
        l=a*Q//b
        h=up(a*Q,b)
        l2=l*l//Q
        h2=up(h*h,Q)
        for j in range(1,2*J,2):
            w+=2*l//j
            z+=up(2*h,j)
            l=l*l2//Q
            h=up(h*h2,Q)
        return w,z+1
    L,H=at(1,3)
    @lru_cache(None)
    def cost(t):
        if t==0:
            return 0,0
        # ln(N/t) = k ln(2) - ln(t/2^m), m=floor(log_2(t)).
        m=t.bit_length()-1
        a,b=at(t-(1<<m),t+(1<<m))
        return 2*t*t*((n-m)*L-b),2*t*t*((n-m)*H-a)
    return Q,cost

def test(n):
    A=signs(n)
    Q,h=price(n)
    N=1<<n
    rho=1+sqrt(2)
    p=.5-log(2)/(4*log(rho))
    lower=upper=0
    bins=[comb(n,j) for j in range(n+1)]
    I=2*sum((n-d)*bins[d] for d in range(n) if d%8 in (3,4))
    for shift in (0,-2):
        w=[c*(x+shift)**2 for c,x in zip(bins,A)]
        need(sum(w)==N*N)
        need(sum(j*a for j,a in enumerate(w))==N*(I-shift*n))
    for d,(b,x) in enumerate(zip(bins,A)):
        need(A[d]-A[n-d]==N*((d==0)-(d==n)))
        if d%2:
            need(x==0)
        else:
            v=2**(-n/2)/2*(-1)**(d//2)*(rho**(p*n-d)+rho**(p*n-n+d)-1)
            v+=(.75 if not d else -.25 if d==n else 0)
            need(abs(v-x/N)<1e-10)
        a,r=h(abs(x))
        c,u=h(abs(x-2))
        lower+=b*(c-r)
        upper+=b*(u-a)
    need(lower>0 or upper<0)
    # N times the entropy change divided by n. Enclosures in millionths.
    low=10**6*lower//(Q*N*n)
    high=up(10**6*upper,Q*N*n)
    need(high-low<=2)
    print(n,low,high)
    return lower>0,low,high

if __name__=='__main__':
    print('n, floor lower and ceil upper of 10^6 times N times change in nats divided by n')
    bounds=[test(n) for n in range(16,321,16)]
    print('positive',sum(x for x,l,h in bounds),'negative',sum(not x for x,l,h in bounds))
    print('PASS. Exact masses, edge counts and directed entropy changes. Trigonometric formula checked numerically.')
