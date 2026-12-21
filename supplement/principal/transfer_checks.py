"""Check the norm, two logistic comparisons, clipped expectations and lower example."""
from core import *
from math import atanh,tanh

def psi(x):
    y=.5+sqrt(x*(1-x))
    return L-eta(y)-eta(1-y)

def slope(b):
    if b==0: return 2
    if b==.5: return 0
    z=2*sqrt(b*(1-b))
    return 2*(1-2*b)*atanh(z)/z

def sigmoid(x):
    if x>=0: return 1/(1+exp(-x))
    return exp(x)/(1+exp(x))

def cases():
    yield [1]
    for k in (1,2,3):
        for y in product((-1,0,1),repeat=1<<k):
            if any(y) and next(t for t in y if t)>0:
                yield y
    rng=Random(5632)
    for k in range(1,9):
        for j in range(8):
            yield [rng.randint(-1000,1000)*(rng.randrange(5)!=0) for _ in cube(k)]

def inspect(r,seed):
    if not any(r): return 0
    n=len(r)
    k=n.bit_length()-1
    v=sum(x*x for x in r)
    w=[(x*x/v,log(n*x*x/v)) for x in r if x]
    b=[0]*(k+1)
    for A,u in enumerate(weights(r)):
        b[A.bit_count()]+=u
    need(sum(b)==n*v)
    u=[(s/(n*v),i,k*psi(i/k) if k else 0.) for i,s in enumerate(b) if s]
    R=[2,4,13][seed%3]
    beta=R*atanh(1/R)
    le(beta,1+1/(3*(R*R-1)))
    h=2*R/(R+1)
    rh=fsum(abs(x)**h for x in r)/n
    for z in (0,.1,.29,.482,.5):
        t=beta*k*psi(z)
        m=slope(z)
        for c in (1,-1):
            func=lambda i:k*psi(z)+m*((i if c==1 else k-i)-k*z)
            le(v/n*fsum(a*exp(-beta*func(i)/R) for a,i,P in u),rh**(2/h))
        lhs=fsum(a*sigmoid(beta*m*(k*z-min(i,k-i))/R) for a,i,P in u)
        rhs=fsum(a*sigmoid((t-d)/R+L) for a,d in w)
        le(lhs,rhs)
        le(fsum(a*sigmoid((t-2*i*beta)/R) for a,i,P in u),
           fsum(a*sigmoid((t-d)/R) for a,d in w))
    # All possible breaks of the clipped expectations with and without slack.
    tt={0,-1,2*k+5}
    tt.update(d for a,d in w)
    for s,i,p in u: tt.update((2*i,2*i*beta,p,p*beta))
    gap=0.
    for t in tt:
        space=fsum(a*max(0,t-d) for a,d in w)
        for tag,c in ((0,L),(1,4)):
            q=[(a,P if tag else 2*i) for a,i,P in u]
            un=fsum(a*max(0,t-x) for a,x in q)
            sl=fsum(a*max(0,t-x*beta) for a,x in q)
            gain=fsum(a*min(max(t,0),x) for a,x in q)
            le(sl,space+c*R)
            le(un-sl,gain/(3*(R**2-1)))
            le(un,space+9+5*gain**(1/3))
            if tag==0: gap=max(gap,un-space)
    return gap

def prelimit(k,d,s):
    # Floating quadrature of the two finite Walsh expressions via independent paths.
    z=lambda i:d**(1/6)*((k-2*i)/sqrt(k)-2*sqrt(d))
    B=[exp(d**(1/3)*z(i)) if 0<=z(i)<=1 else 0 for i in range(k+1)]
    q=fsum(a*a*(comb(k,i)/(1<<k)) for i,a in enumerate(B))
    need(q>0)
    le(log(q),-2*d)
    rho=exp(-s/d**(1/3))
    q0=(1+rho)/2
    # Given i negative bits, count flips among negative and positive sites.
    pairs=0
    for i,bi in enumerate(B):
        if not bi: continue
        for j,bj in enumerate(B):
            if not bj: continue
            cond=fsum((comb(i,h)*comb(k-i,l))*q0**(k-h-l)*(1-q0)**(h+l)
                      for h in range(i+1) if 0<=(l:=j-i+h)<=k-i)
            pairs+=bi*bj*(comb(k,i)/(1<<k))*cond
    # Krawtchouk products summed directly for the low spatial support.
    val=0
    for m in range(k+1):
        polys=fsum(B[i]*sum((-1)**j*comb(m,j)*comb(k-m,i-j)
                           for j in range(max(0,i+m-k),min(m,i)+1))
                   for i in range(k+1) if B[i])
        val+=comb(k,m)/(1<<k)*(polys*polys/(1<<k))*rho**m
    eq(val/pairs,1)
    return exp(s*d**(2/3))*val/q

def mgf(s,d,N=56):
    # Direct and rearranged Gaussian density, and limiting integral.
    g=[(j+.5)/N for j in range(N)]
    l=d**(1/3)
    rho=exp(-s/l)
    y1=fsum(exp(-z*z/(2*l)) for z in g)/N
    y2=y3=y4=0.
    for z in g:
        for w in g:
            a=2*sqrt(d)+z/sqrt(l)
            b=2*sqrt(d)+w/sqrt(l)
            y2+=exp(s*l*l+sqrt(d)*(a+b)-2*d-(a+b)**2/(4*(1+rho))-(a-b)**2/(4*(1-rho)))
            y3+=exp(s*l*l-2*d*tanh(s/(2*l))-l*tanh(s/(2*l))*(z+w)
                    -(z+w)**2/(4*l*(1+rho))-(z-w)**2/(4*l*(1-rho)))
            y4+=exp(s**3/12-s*(z+w)/2-(z-w)**2/(4*s))
    eq(y2/y3,1)
    return y3/N**2/sqrt(2*pi*l*(1-rho*rho))/y1,y4/N**2/sqrt(4*pi*s)

if __name__=='__main__':
    gaps=[inspect(r,j) for j,r in enumerate(cases())]
    print('Real tests modulo global sign on nonzero ternary arrays through k=3, constant, and random samples',len(gaps))
    print('Largest tested loss at unadjusted 2a',round(max(gaps),9))
    need(max(gaps)>0)
    for d in (1,3,6):
        print('d',d,'paired cube to Walsh checks for s=2 and k=32,64,128',
              *[round(prelimit(k,d,2),8) for k in (32,64,128)])
    for s in (1,3,5,10):
        vals=[mgf(s,d) for d in (8,512,32768)]
        print('s',s,'Gaussian M at d=8,512,32768 and limit, midpoint rule',
              *['%.8g'%a for a,b in vals],'%.8g'%vals[0][1])
    need(exp(125/12-5-1/20)/sqrt(20*pi)>8)
    print('PASS. Floating checks only. The two successive limits are proved separately.')
