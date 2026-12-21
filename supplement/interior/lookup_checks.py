"""Check address label factorization, marked information and the limiting integrals."""
from quad import *

def addr(k):
    m=2**k
    f=tuple(-1 if ((s>>k)>>(s%m))&1 else 1 for s in cube(k+m))
    w=wht(f)
    need(sum(z!=0 for z in w)==4**k)
    need(all(abs(w[s])==(len(f)//m if (s>>k).bit_count()==1 else 0) for s in range(len(f))))
    eq(H([a*a for a in w]),2*k*log(2))
    need(influence(f)==len(f)*(2+k)//2)
    x=biases(k)+tuple(Q((-1)**(i%3),i+2) for i in range(m))
    b,u,p=tab(f,x)
    r=[[tab(tuple(int(a==j) for a in cube(k)),x[:k])[0][s] for j in range(m)] for s in cube(k)]
    total=0
    for s in cube(k):
        l=sum(t*t for t in r[s])
        W=prod(Q(1,2) if s>>i&1 else (1+x[i]**2)/2 for i in range(k))
        need(l==W and all(t*t/l<=Q(1,2**s.bit_count()) for t in r[s]))
        eq(H([a*a for a in r[s]]),fsum(log(2) if s>>i&1 else
          H([(1+x[i])**2,(1-x[i])**2]) for i in range(k)))
        for j in range(m):
            a=b[s]-x[k+j]*b[s+(1<<(k+j))]
            c=b[s+(1<<(k+j))]
            need(c==r[s][j] and a==sum(t*x[k+h] for h,t in enumerate(r[s]) if h!=j))
            total+=u[s]*c*c
    need(total==1)
    return m*m

def sample(k,q,R):
    S=0
    baseline=0.
    for _ in range(2400):
        def draw():
            return R.uniform(-1,1) if R.random()<=1.5*q else R.choice((-1.,1.))
        # Generate an address label from the mixture, then the vector of indicator amplitudes.
        w=[1.]
        for i in range(k):
            x=draw()
            active=R.random()<(1-x*x)/2
            a,b=(.5,-.5) if active else ((1+x)/2,(1-x)/2)
            w=[z*y for y in (a,b) for z in w]
        j=R.choices(range(len(w)),[v*v for v in w])[0]
        a=fsum(v*draw() for i,v in enumerate(w) if i!=j)
        baseline+=log(fsum(v*v for v in w)/w[j]**2)
        S+=smooth(a/w[j])
    return baseline/(2400*k),S/(2400*k)

if __name__=='__main__':
    print('Rational marked label comparisons by full cubes',sum(addr(k) for k in range(1,4)))
    c=pi/4-.5+log(2)/2
    c0=7/6-pi/4+log(2)/2
    m=cl=0.
    for t,z in intervals(rule(96),-1.,1.):
        s=(1+t*t)/2
        m+=.75*z*s*H([(1+t)**2,(1-t)**2])
        cl-=.75*z*s*log(s)
    eq(c,m+log(2)/2)
    eq(c0,cl+log(2)/2)
    eq(c+c0,log(2)+2/3)
    a=fsum(.75*w*sqrt(1-t*t)/(1+sqrt(1-t*t)) for t,w in intervals(rule(96),-1.,1.))
    eq(a,3-3*pi/4)
    # Rotating a normalized Gaussian pair. Integrands homogeneous, mean radius squared 2.
    vals=list(intervals(rule(96),0.,pi/4,pi/2))
    z=4/pi*fsum(w*cos(t)**2*GM(sin(t)/cos(t)) for t,w in vals)
    y=4/pi*fsum(w*cos(t)**2*smooth(sin(t)/cos(t)) for t,w in vals)
    eq(z,a)
    X=4/3-pi/6+5*log(2)/3
    Z=-7/6+pi/3+5*log(2)/3
    eq(X-Z,.5+2*a/3)
    eq(Z,2*c/3+smooth(1)/3+2*y/3)
    print('Lookup limits X/I, Z/I, lost Z/I and lost fraction',*('%.8f'%r for r in (X,Z,2*c/3,2*c/(3*Z))))
    R=Random(31313)
    for q in (1/3,2/3):
        for k in (3,6,9):
            l,h=sample(k,q,R)
            print('q %.3f k %d mean -log w/k %.5f target %.5f and sampled data price/k %.5f'%(q,k,l,q*c,h))
    print('PASS. Sampling is diagnostic only. Numerical integral checks and small exact transforms are separate.')
