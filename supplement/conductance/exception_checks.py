"""Exact averaging and path tests. Numerical capped prices, light slices."""
from core import *

def compare(v,A,h,rng):
    N=len(v)
    n=N.bit_length()-1
    scale=dot(v[0],v[0])
    nb=[[x^(1<<i) for i in range(n)] for x in range(N)]
    d=max(sum(y in A for y in row) for row in nb)
    need(4*d<=n)
    w=list(v)
    for x in A:
        u=[v[y] for y in nb[x] if y not in A]
        w[x]=tuple(Fr(sum(u0),len(u)) for u0 in zip(*u))
    E=R=W=Q=W0=W1=W2=Fr(0)
    for x,y,i in edges(n):
        a=(x in A)+(y in A)
        L=vec_dist(v[x],v[y])
        b=vec_dist(w[x],w[y])
        c=h if a==0 else rng.choice([Fr(1,16),Fr(1,4),Fr(1),Fr(4),Fr(100)])
        E+=c*L
        R+=1/c
        W+=b
        if a==0:W0+=L
        if a==1:
            W1+=L
            Q+=b
        if a==2:W2+=b
    need(4*h*R>=N*n)
    need((n-3*d)*Q<=4*d*W0)
    need((n-2*d)*W2<=3*d*(W0+Q))
    need(W<=13*W0)
    need((n-d)*sum(vec_dist(x,y) for x,y in zip(w,v))<=W1)
    need(total(vec_weight(w))*2==N*W)
    E/=N*scale
    R/=N
    p=vec_weight(v)
    b=[min(h*s.bit_count()/13,3*n) for s in range(N)]
    t=dot(b,p)/sum(p)
    le(t,(h*W0+8*W1)/(N*scale))
    le(t,E+64*R)
    le(H(p),t+log(sum(exp(-x) for x in b)))
    le(H(p)-E,85*R)
    return bool(W2)

def test_slice(k,r,a):
    n=k+r
    h=4**r+a
    mu=2**(-r)
    t=1/(1+exp(2*a))
    u=[sqrt(t) if x else sqrt(1-t) for x in (0,1)]
    # Normalized amplitude (in the input rather than Walsh basis).
    v=[prod((u[0]+(-1)**((x>>i)&1)*u[1])/sqrt(2) for i in range(k))
       if x<1<<k else 0 for x in cube(n)]
    eq(dot(v,v),1)
    E=R=0.
    for x,y,i in edges(n):
        c=a if x<1<<k else h
        R+=1/c
        E+=c*(v[x]-v[y])**2
    eq(R/(1<<n),mu*(k/2+r)/a+(n/2-mu*(k/2+r))/h)
    eq(E,a*(2*k*t+r))
    eq(H(weights(v))-E,k*log1p(exp(-2*a))+r*(log(2)-a))

def main():
    rng=Random(235)
    count=paired=0
    for n in (4,5,6,7,8):
        for i,v in enumerate(vec_cases(n,rng,24)):
            # Adjacent pairs and subcubes use at most max(1,b) in-set neighbors.
            if i%4==0:A=set()
            elif i%4==1:A={0}
            elif i%4==2:A=set(cube(n//4))
            else:
                A=set()
                for x in rng.sample(cube(n),1<<n):
                    if all(sum((x^(1<<j)^(1<<k)) in A for k in range(n))<n//4
                           for j in range(n)):
                        A.add(x)
            h=rng.choice([Fr(1,16),Fr(1),Fr(16),Fr(500)])
            paired+=compare(v,A,h,rng)
            count+=1
    print('Exact interpolation, mixed and internal bounds:',count,'fields,',paired,'nonzero interior sums')
    for r in range(1,5):
        for k in (0,1,2,5):
            for a in (.25,1.,3.):test_slice(k,r,a)
    print('Direct light slice comparisons: 48, through 9 bits, numerical')
    print('r, k=r^2, a, R, uniform upper 172 R, no-diagonal lower')
    for a in (.25,1.,2.):
        for r in (8,16,64,128):
            k=r*r
            mu=2**(-r)
            R=mu*(k/2+r)/a+((k+r)/2-mu*(k/2+r))/(4**r+a)
            w=k*log1p(exp(-2*a))+r*(log(2)-a)
            print(r,k,a,'%.7g %.7g %.7g'%(R,172*R,w))
            if r==128:need(w>172*R)
    print('Last table uses formulas only. A negative lower estimate is vacuous.')

if __name__=='__main__':main()
