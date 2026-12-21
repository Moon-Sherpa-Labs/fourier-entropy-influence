"""Test the powered Gaussian convolution and its mixed derivative correction."""
from noise_checks import heat,nodes
from core import *

def step(s,z,w,h,d,L,lam,N=8,gamma=None):
    a=d/(1+d)
    p=(1+d)/2
    if gamma is None:gamma=1-d
    S=a*s
    root=sqrt(L*L+S)
    V=heat(S,z,L,N)
    def branch(e,f):
        x=1+(w+h)*e
        y=1+(w-h)*f
        if not x or not y:return 0.
        u=-log(x*y)/2
        v=log(y/x)/2
        need(s+u+1.e-7>=abs(z+v))
        leaf=sqrt(L*L+S+a*u)
        integral=2*u/(root*leaf*(root+leaf))
        r=log(heat(S+a*u,z+v,L,N)/V)*gamma+lam*d*d*integral
        return (x*y)**p*(d if e!=f else 1)*exp(r)/(2*(1+d))
    return fsum(branch(e,f) for e in (-1,1) for f in (-1,1))

def form(s,z,d,L,lam,N=10):
    a=d/(1+d)
    g=1-d
    S=a*s
    X=S+L*L
    base=heat(S,z,L,N)
    v=[0.]*5
    for r,p in nodes(N):
        t=r/(L*L+4*S*r)
        e=-2*t*z
        w=p*exp(-t*z*z)/sqrt(1+4*S*r/(L*L))/base
        for j,u in enumerate((1,e,e*e-2*t,e**3-6*e*t,e**4-12*t*e*e+12*t*t)):
            v[j]+=w*u
    eq(v[0],1.)
    c=lam*d*d/X**1.5
    A=g*v[1]
    T=g*a*v[2]+c
    B=g*v[2]-g*d*v[1]**2
    C=g*a*v[3]-g*d*a*v[1]*v[2]+c*A
    D=g*a*a*v[4]-g*d*a*a*v[2]**2+2*c*g*a*v[2]+c*c-1.5*a*c/X
    eq(T,a*B+d*d/(1-d*d)*A*A+c)
    return (-T+a*B+(1-a)*D)/2, -d*A+C, (-(1-d*d)+(1-2*d)*T+a*D+(1-a)*B)/2

def sample():
    high=mx=0.
    count=0
    L=16
    lam=3.
    for d in (.0001,.02,.2,.5,.8,.97):
        for s in (1.1,10.,1000.,1.e5,1.e8):
            for z in (0.,min(s-.95,10.),-min(s-.95,3*sqrt(L*L+s*d)),.1-s/5):
                for xi,yi in ((1,1),(-1,1),(.5,1),(.99999999,.9999),(.8,.75),(.09,.09),
                              (.012,.012),(.05,.049999),(-.32,.405),(-.8,-.8),(-.6,-.59)):
                    w,h=(xi+yi)/2,(xi-yi)/2
                    x=step(s,z,w,h,d,L,lam,N=6)
                    y=step(s,z,w,h,d,L,lam,N=10)
                    eq(x,y)
                    le(x,1)
                    high=max(high,abs(x-y))
                    mx=max(mx,x-1)
                    count+=1
    print('diagnostic width 16 and correction 3, cases, max integration difference and positive excess',
          count,'%.2g'%high,'%.2g'%mx)

def pairs():
    for rho in (.05,.3,.5,.95):
        # Gaussian rectangle illustration at fixed rho.
        N=55
        u=[(i+.5)/N for i in range(N)]
        def ratio(d):
            A=fsum(exp(-2*t-t*t/(2*d)) for t in u)/N
            C=fsum(exp(-2*(t+v)/(1+rho)-(t+v)**2/(4*d*(1+rho))
                           -(t-v)**2/(4*d*(1-rho))) for t in u for v in u)/N**2
            s=2*d+.5*log(2*pi*d)-log(A)
            logp= -4*d/(1+rho)-log(2*pi*d*sqrt(1-rho*rho))+log(C)
            return exp(logp+2*s/(1+rho)+rho/(1+rho)*log(1+(1-rho)*s))
        print('rho',rho,'normalized Gaussian ratios at d=10,100,1000',
              *['%.6g'%ratio(d) for d in (10,100,1000)])

if __name__=='__main__':
    sample()
    for s,z,d in ((10,4,.5),(400,-150,.8),(2000,200,.97),(300,250,.02)):
        L=16
        lam=3
        a,b,c=form(s,z,d,L,lam)
        def Q(w,h):
            return step(s,z,w,h,d,L,lam,N=10)
        u=.0003
        num=((Q(u,0)-1)/u**2,(Q(u,u)-Q(u,-u))/(2*u**2),(Q(0,u)-1)/u**2)
        err=max(abs(x-y) for x,y in zip((a,b,c),num))
        need(err<1.e-7)
        need(c<0 and a-b*b/(4*c)<0)
        print('s z delta, optimized quadratic coefficient, max difference',
              s,z,d,'%.8g'%(a-b*b/(4*c)),'%.3g'%err)
    pairs()
    print('PASS. Numerical tests only. Diagnostic parameters do not certify the existential choices.')
