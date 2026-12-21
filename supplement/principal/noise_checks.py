"""Deterministic quadrature and exact small event probabilities for NOISE."""
from core import *
from functools import lru_cache

@lru_cache(maxsize=4)
def nodes(m):
    return [(exp(i/m),exp(i/m-exp(i/m))/m) for i in range(-46*m,4*m+1)]

@lru_cache(maxsize=800)
def heat(S,z,L,m):
    # K_L(z)=integral_0^infty exp(-r-r z^2/L^2) dr. Gaussian convolution is explicit.
    if S==0: return 1/(1+z*z/(L*L))
    return fsum(w*L/sqrt(L*L+4*S*r)*exp(-r*z*z/(L*L+4*S*r)) for r,w in nodes(m))

def F(s,z,w,h,delta,L=8.,lam=1.,m=6):
    alpha=delta/(1+delta)
    q=(1+delta)/2
    U=heat(alpha*s,z,L,m)
    need(U>0)
    def step(e,f):
        a=1+(w+h)*e
        b=1+(w-h)*f
        if a==0 or b==0: return 0.
        need(a>0 and b>0)
        x=s-log(a*b)/2
        y=z+log(b/a)/2
        need(x>=abs(y)-1.e-8)
        power=(a*b)**q
        rate=2*delta**2*lam*(x-s)/(sqrt(1+alpha*x)+sqrt(1+alpha*s))
        return power*exp(rate)*heat(alpha*x,y,L,m)/U*(1 if e==f else delta)/(2*(1+delta))
    return fsum(step(e,f) for e in (-1,1) for f in (-1,1))

def quadratic(s,z,delta,L=8,lam=1):
    a=delta/(1+delta)
    S=a*s
    c=lam*delta**2/sqrt(1+S)
    u=heat(S,z,L,10)
    def deriv(j):
        sm=[]
        for r,w in nodes(10):
            p=r/(L*L+4*S*r)
            v=sqrt(1+4*S*r/(L*L))
            z1=-2*p*z
            t=(1,z1,z1*z1-2*p,z1**3-6*p*z1,z1**4-12*p*z1*z1+12*p*p)
            sm.append(t[j]*w*exp(-p*z*z)/v)
        return fsum(sm)/u
    ss=a*a*deriv(4)+2*c*a*deriv(2)+c*c-c*a/(2*(1+S))
    return (-c+(1-a)*ss)/2, -delta*deriv(1)+a*deriv(3)+c*deriv(1)

def eventcheck(k,delta):
    rho=(1-delta)/(1+delta)
    K=1<<k
    subsets0=[[j for j in range(K) if m>>j&1] for m in range(1,1<<K)]
    chars=[[sum((-1)**(u&v).bit_count() for v in sub) for u in cube(k)]
           for sub in subsets0]
    n=0
    largest=0
    for t,A in enumerate(subsets0):
        for j,B in enumerate(subsets0[:t+1]):
            direct=sum(((1-rho)/2)**(x^y).bit_count()*((1+rho)/2)**(k-(x^y).bit_count())
                      for x in A for y in B)/K
            spec=sum(rho**u.bit_count()*chars[t][u]*chars[j][u] for u in cube(k))/(K*K)
            need(direct==spec)
            s=-log(len(A)*len(B)/(K*K))/2
            z=log(len(B)/len(A))/2
            d=float(delta)
            a=d/(1+d)
            right=exp(-(1+d)*s+2*d*d*s/(sqrt(1+a*s)+1))*heat(a*s,z,8,8)
            le(float(direct),right)
            if len(A)<K or len(B)<K: largest=max(largest,float(direct)/right)
            n+=1
    return n,largest

if __name__=='__main__':
    count=0
    high=0
    worst=0.
    for delta in (.0002,.002,.02,.065):
        for s in (1.,30.,2000.,300000.,1.e8):
            for z in (0.,min(s-.8,10.),-min(s-.8,5*sqrt(1+s*delta))):
                for xi,yi in ((1,1),(-1,1),(0,1),(.9999999,.99999),(.99,.93),(.7,.7),
                              (.1,.1),(.05,.0499),(.01,.01),(-.33,.28),(-.6,-.59),(.02,.01999999)):
                    w,h=(xi+yi)/2,(xi-yi)/2
                    a=F(s,z,w,h,delta)
                    b=F(s,z,w,h,delta,m=10)
                    eq(a,b)
                    high=max(high,abs(a-b))
                    worst=max(worst,b-1)
                    le(b,1)
                    count+=1
    print('One-step samples at diagnostic L=8, lambda=1',count,
          'max difference of quadratures %.1g, positive overshoot %.1g'%(high,worst))
    for s,z,d in ((1,0,.05),(9,-4,.1),(1000,24,.03)):
        a,b=quadratic(s,z,d)
        e0=.001
        co=(F(s,z,e0,0,d,m=10)-1)/(e0*e0)
        mixed=(F(s,z,e0,e0,d,m=10)-F(s,z,e0,-e0,d,m=10))/(2*e0**2)
        need(abs(co-a)<1.e-7 and abs(mixed-b)<1.e-7)
        print('Taylor coefficients w^2, wh',s,z,d,'%.8g %.8g'%(a,b))
    a,b=quadratic(1,0,1/16,L=4,lam=0)
    gain=F(1,0,.02,0,1/16,L=4,lam=0,m=10)-1
    need(a>0 and gain>1.e-9)
    print('Preserved failure at lambda=0, L=4, s=1, z=h=0, w=.02, delta=1/16',
          'quadratic %.8g actual excess %.8g'%(a,gain))
    for k in (1,2,3):
        n,t=eventcheck(k,Fr(1,20))
        print('k',k,'nonempty unordered event pairs',n,'largest nontrivial ratio %.8g'%t)
    print('PASS. Exact pair/transform identities. Numerical induction tests do not fix proof constants.')
