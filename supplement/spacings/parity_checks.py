"""Top coefficient bounds, the switch formula, and three simultaneous windows."""
from dimension_checks import K, slope
from common27 import *
from math import ceil, log1p

def cap(f,count):
    n=len(f).bit_length()-1
    if not n:return
    D=len(f)
    z=wht(f)
    v=[x*x for x in z]
    I=Fr(total(v),D*D)
    need(Fr(influence(f),D)==I)
    for j in range(n):
        u=sum(f[x]!=f[x^(1<<j)] for x in cube(n))
        need(abs(z[-1])<=u)
        count['site bounds']+=1
    top=v[-1]
    small=sum(x for x in v if x<=top)
    clipped=sum(min(x,top) for x in v)
    need(0<=small<=clipped<=D*D)
    if top==0:
        need(clipped==small==0)
        count['zero top']+=1
    elif top*e<D**2:
        le(log(D*D/top)*(clipped-2*top)/(D*D),H(v))
        count['entropy bounds']+=1
    if n>=3 and 0<I<2*log(n) and (2*log(n)/n)**2<1/e:
        le(2*log(n)*clipped/(D*D*I),log(n)/log(n/(2*log(n)))*H(v)/I+4*log(n)/n)
        count['normalized bounds']+=1
    prices=[(x/(D*D),log(D*D/x),i.bit_count()) for i,x in enumerate(v) if x]
    err=fsum(p*max(0,y-2*d*log(d)) for p,y,d in prices if d)
    le(err,K*I)
    for t in (1.01,1.99,2.,3.,11.,18.,37.):
        le(fsum(min(p,exp(-t)) for p,y,d in prices),(K+slope(t))*I/t+exp(-t))
        for s in (0.,1.):
            left=fsum(p*min(t,y+s*d) for p,y,d in prices if d)
            le(left,(K+slope(t,s))*I)
            count['truncated comparisons']+=1
    count['signs']+=1

def small_switch(f,m,n,count):
    k=len(f).bit_length()-1
    r=(n-1).bit_length()
    N=n-r
    unused=N-k*m-1
    need(unused>=1)
    a=Fr(1,1<<r)
    g=[]
    for x in cube(n):
        if not x>>N:
            g.append(par(x))
        else:
            g.append(par((x>>(k*m))&1)*prod(f[x>>(j*k)&(len(f)-1)] for j in range(m)))
    need(sum(g)==0)
    w=weights(g)
    need(Fr(w[-1],sum(w))==a*a)
    need(Fr(total(w),sum(w))==(1-a)*(1+m*Fr(influence(f),len(f)))+a*n)
    need(sum(w[:1<<N])-w[(1<<N)-1]==(1-a)**2*sum(w))
    for j in range(m*k+1,N):
        need(sum(g[x]!=g[x^(1<<j)] for x in cube(n))==len(g)*a)
    for x in cube(n):
        s=sum(g[x]!=g[x^(1<<j)] for j in range(n))
        word=x>>N
        if word.bit_count()>=2:
            target=1+sum(f[x>>(j*k)&(len(f)-1)]!=f[(x>>(j*k)&(len(f)-1))^(1<<i)]
                         for j in range(m) for i in range(k))
            need(s==target)
            count['ordinary vertices']+=1
        if word==0:
            need(s>=N)
            count['rare vertices']+=1
    count['switched signs']+=1
    cap(g,count)

def flat(r):
    # Dimension 2^r, two-bit one-point seed. Conditional on the main
    # component the degree is 1+Bin(2m,1/2) and sensitivity has the same law
    # away from exceptional selector words. Use additive concentration in logs.
    n=1<<r
    L=2*r*log(2)
    w=L**.8
    m=ceil((L+w/2)/log(4))
    a=Fr(1,n)
    need(n-r>2*m+1)
    I=(1-a)*(1+m)+a*n
    y=m*log(4)-2*log1p(-float(a))
    # Independent enclosure 0 < -2 log(1-a) <= 2a/(1-a), even on underflow.
    need(m*log(4)>=L and L+w-m*log(4)>2*a/(1-a))
    need(L<=y<=L+w)
    if r==16:
        need(I>L and m==21)
        print('Rejected early example',r,m,str(I),round(L,7))
        return
    need(I<=L)
    t=w-abs(float(I-(m+1)))
    need(t>0)
    log_z=log(2)-t*t/m
    log_r=log(r+3)-r*log(2)
    upper=log(2)+max(log_r,log_z)
    need(upper<-sqrt(L))
    need(n-I>w)
    need(Fr(1,n*n)<a)
    print('r, m, L/I, log failure upper, log tolerance',r,m,round(L/float(I),8),
          round(upper,3),round(-sqrt(L),3))

if __name__=='__main__':
    c=Counter()
    for _,_,f in laws():
        if f is not None:cap(f,c)
    print('Direct cap checks',dict(c))
    d=Counter()
    for f in [[1,-1],[-1,1,1,1],[-1]+[1]*7,[1,1]]:
        for n,m in [(10,1),(12,2)]:small_switch(f,m,n,d)
    print('Switched input tables',dict(d))
    for r in [16,64,256,1024,4096]:flat(r)
