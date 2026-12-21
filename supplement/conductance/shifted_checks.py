"""Planar check using all switch intervals in angle, quadrature for the Gaussian radius."""
from core import *
from math import atan2, acos, atan
from functools import lru_cache

@lru_cache(None)
def tail_integral(beta,angle):
    if not angle:return 0.
    m=2048
    return (angle/(3*m))*fsum(
        (1 if i in (0,m) else 2+2*(i%2))*exp(-beta/(2*cos(angle*i/(2*m))**2))
        for i in range(m+1))

def conditional(directions,b):
    # Uniform direction. Positive arcs have length b.
    cuts=sorted({0.,2*pi}|{(x+d*b/2)%(2*pi) for d in (-1,1) for x in directions})
    m=len(directions)
    r=[0.]*m
    I=0.
    if b<=1e-14:
        r[0]=13/3
        return r,I
    for a,z in zip(cuts,cuts[1:]):
        if z-a<1e-12:continue
        t=(z+a)/2
        f=[1 if abs((x-t+pi)%(2*pi)-pi)<b/2 else -1 for x in directions]
        u=(z-a)/(2*pi)
        I+=u*influence(f)/m
        for s,c in enumerate(weights(f)):
            p=c/(m*m)
            r[s]+=u*(eta(p)+13/3*p)
    return r,I

def planar(v,beta):
    n=len(v).bit_length()-1
    M=len(v)
    scale=dot(v[0],v[0])
    dirs=[atan2(y,x) for x,y in v]
    cuts=sorted({0.,pi}|{acos(dot(x,y)/scale) for x in v for y in v})
    last,il=conditional(dirs,0.)
    r=last.copy()
    I=il
    # The angular average is linear in b between pairwise collision angles.
    for a,b in zip(cuts,cuts[1:]):
        now,ic=conditional(dirs,b)
        w=(tail_integral(beta,b)-tail_integral(beta,a))/(b-a)
        for s in range(M):r[s]+=w*(now[s]-last[s])
        I+=w*(ic-il)
        last,il=now,ic
    K=2/(pi*M)*fsum(tail_integral(beta,acos(dot(v[x],v[y])/scale)) for x,y,i in edges(n))
    eq(I,K)
    alpha=2/pi*exp(-beta)
    target=[0.]*M
    for j,c in enumerate([alpha,alpha*beta/2,alpha*(1-beta)**2/6],start=1):
        a=wht([sum(dot(v[x],v[x^s])**j for x in cube(n)) for s in cube(n)])
        need(sum(a)==M*M*scale**j and min(a)>=0)
        for s,t in enumerate(a):
            p=t/sum(a)
            target[s]+=c*(eta(p)+p)
    for s in range(M):le(target[s],r[s])
    if abs(beta-.237722662349)<1e-11:
        V=sum(sqrt(vec_dist(v[x],v[y])/scale) for x,y,i in edges(n))/M
        le(I,1.2851927208*alpha*V)
    return M

def main():
    rng=Random(236)
    c=m=0
    for n in range(1,6):
        for v in vec_cases(n,rng,12):
            for beta in (.237,.237722662349,.239):
                m+=planar(v,beta)
                c+=1
    print('Numerical shifted projection check at three shifts:',c,'plane tests and',m,'Walsh entries.')
    print('Gaussian radius by Simpson quadrature. Includes empty label in the scalar tests.')
    u=2.8713635014455465
    beta=.2377226623492817
    angle=2*atan(u)
    f=lambda b,t:tail_integral(b,t)/(2*exp(-b)*sin(t/2))
    eq(f(beta,angle),1.28519272072195)
    print('saddle angle %.10f radians'%angle)
    print('beta, factor at saddle angle, largest factor on angular grid')
    for b in (.01,.1,.2,beta,.25,.5,1):
        g=max(f(b,pi*i/128) for i in range(1,129))
        le(1.2851927207,f(b,angle))
        if b==beta:le(g,1.2851927208)
        print('%.9f %.9f %.9f'%(b,f(b,angle),g))

if __name__=='__main__':main()
