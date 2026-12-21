"""Rational grid rounding, kernel and extrapolation checks. No giant cubes."""
from common29 import *
from math import sin, cos, pi, cosh

def cheb(n,x):
    a,b=1,x
    for j in range(n):
        a,b=b,2*x*b-a
    return a

def grid(c):
    for N in [3,8,17,37,60]:
        for d in sorted(set([1,2,N//2,min(8,N),N])):
            # Integer upper bound using 3 > e. Check one real polynomial exactly.
            B=ceil(10*Fr(3*N,d)**d)
            need(sum(comb(N,a) for a in range(d+1))*10<=B)
            P=lambda z:cheb(d,1-Fr(2*z,N))
            v=[round(B*t) for t in finite_diffs(P(i) for i in range(d+1))]
            for z in range(4*N+1):
                q=Fr(sum(comb(z,a)*y for a,y in enumerate(v)),B)
                p=P(z)
                need(abs(p-q)<=max(1,Fr(z,N)**d)*Fr(1,20))
                if p!=q:c['rounded with error']+=1
                if z>N:
                    need(abs(p)<=(Fr(4*z,N))**d and abs(q)<=Fr(12*z,N)**d)
                    c['exterior points']+=1
                else:
                    need(abs(q)<=Fr(21,20))
                    c['interior points']+=1
    for l in (1,2,3,7,12,27,83,190):
        a=Counter(i+j for i in range(l) for j in range(l))
        need(3*sum(x*x for x in a.values())==2*l**3+l)
        # |t| times the kernel, integrated by exact Fourier formula
        # (floats only for pi). |t| integral is pi^2 at zero, -4/k^2 for odd k.
        first=fsum(x*y*(pi*pi if i==j else -4/(i-j)**2 if (i-j)%2 else 0)
                   for i,x in a.items() for j,y in a.items())
        need(first>0)
        le(first,2*pi**2*l*l)
        le(first/(2*pi*sum(x*x for x in a.values())),5/l)
        c['kernels']+=1

def extrapolate(c):
    for d,T,B,v in product((0,1,2,7,18),(.1,2.,7.),(0,.4,2.),(.01,.5,6.,15.)):
        # Q(t)=T_{d-j}(1-2t/T)*(1+Bt/j)^j, bounded by exp(Bt).
        for j in range(d+1):
            q=cheb(d-j,1+2*v/T)*(1-B*v/j if j else 1)**j
            h=acosh(1+2*v/T)
            if q:
                le(log(abs(q)),h*d+B*T*(1-exp(-h))/2)
                le(log(abs(q)),2*d*sqrt(v/T)+B*sqrt(v*T))
            c['extrapolations']+=1

def growth(c):
    for u in (1024,2048,65536,1048576):
        t=(u/(40*log(u)))**2
        for L in (1,8,96,512):
            N=ceil(12*e*t*L)
            d=floor(L*sqrt(t)/10)
            logb=-L-N*log(N/L)/2
            need(N<=L*2**40 and 0<=d<=N)
            le(-2*logb/u,N*log(2))
            le(-2*L+2*L/u+2*d*sqrt(2/t)+2*sqrt(2)*L*sqrt(t)*log(t)/u,-1.5*L)
            for r in (40,54,100):
                p=2.**(-r)
                s=u/(u-1)
                for x in (0,.125,.9,1,1.5,sqrt(t),t):
                    logy=log1p((1-x)*p/(1-p))
                    val=L/p/s*log1p(p*(x**s-1)+(1-p)*expm1(s*logy))
                    le(0,val)
                    le(val,2*L/u if x<=1 else 2*L*x*log(t)/u)
                    c['likelihoods']+=1
            for r in (2**20,2**44):
                ok=(-r*(d+1)/16<=logb-log(2))
                c['separation met' if ok else 'separation rejected']+=1
                if r==2**44:need(ok)
            M=ceil(16000**2*L*(u/log(u))**2)
            l=ceil(800*sqrt(M*L))
            j=2*(l-1)
            need(j<=M)
            le(40*sqrt(M*L)/l,.05)
            le(j*u/M,log(u)/10)
            le(j*u/M*log(12)+1+log(L/M),-log(4))
            le(log(1.05)+log1p(exp(-u*log(1.05)))/u,log(1.1))
            if L>=96:
                le(.01+2.1**2*exp(-(2*log(2)-1)*L*(1-2/u)),.04)
            c['scale controls']+=1

if __name__=='__main__':
    c=Counter()
    grid(c)
    extrapolate(c)
    growth(c)
    print('Power norms, extensions, integer rounding',dict(c))
