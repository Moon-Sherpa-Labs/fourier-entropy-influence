"""Direct affine projection and positive comparisons on small cubes."""
from core import *

def subspaces(n):
    all0={frozenset([0])}
    for _ in range(n):
        all0.update({v|frozenset(u^x for u in v) for v in all0 for x in cube(n)})
    return sorted((sorted(v) for v in all0 if len(v)>1),key=lambda x:(len(x),x))

def fixtures(n):
    pairs=[]
    for V in subspaces(n):
        dual={x for x in cube(n) if all((x&y).bit_count()%2==0 for y in V)}
        left=set(cube(n))
        while left:
            s=min(left)
            U=sorted(q^s for q in dual)
            left.difference_update(U)
            bits=sum(t for t in V if t.bit_count()==1)
            pos=(len(V)==1<<bits.bit_count())
            pairs.append((V,s,U,bits if pos else 0))
    return pairs

def chk(f,data):
    V,s,U,bits=data
    n=len(f).bit_length()-1
    r=len(V).bit_length()-1
    N=len(f)
    v=wht(f)
    g=[sum(f[x^y]*(-1)**((s&y).bit_count()) for y in V) for x in cube(n)]
    need(wht(g)==[len(V)*z if j in U else 0 for j,z in enumerate(v)])
    need(all(abs(x)<=len(V) and x%2==0 for x in g))
    tot=sum(v[t]**2 for t in U)
    need(sum(x*x for x in g)*N==len(V)**2*tot)
    if not tot:return None
    if bits:
        h=[x*(-1)**((j&s).bit_count()) for j,x in enumerate(g)]
        need(all(h[j^z]==h[j] for z in V for j in cube(n)))
        need(sum((t&~bits).bit_count()*v[t]**2 for t in U)*len(V)**2==total(weights(h)))
    else:
        h=g
    denom=N*len(V)
    bins=[]
    for j in range(r):
        b=1<<(r-j)
        row=[x if b<2*abs(x)<=2*b else 0 for x in h]
        count=sum(t!=0 for t in row)
        need(count*N<=tot*4**(r-1))
        if count:
            bins.append((weights(row),log(N/count),count*b*b*N))
    need(all(a<=r*sum(b[i] for b,t,p in bins) for i,a in enumerate(weights(h))))
    b=log(N*N/tot)-2*(r-1)*L
    le(b,min(t for v,t,p in bins))
    c=d=0.
    for rho in (.25,.75):
        delta=(1-rho)/(1+rho)
        gamma=rho/(1+rho)
        bound=exp(-delta*b)/(1+(1-rho)*max(0,b))**gamma
        actual=fsum(v[t]**2*rho**(t&~bits).bit_count() for t in U)/tot
        c=max(c,actual/(r*bound))
        high=0
        for u,t,p in bins:
            norm=fsum(x*rho**j.bit_count() for j,x in enumerate(u))
            high=max(high,norm/p*(1+(1-rho)*t)**gamma*exp(delta*t))
        le(actual,4*high*r*bound)
    for B in (0.,1.,3.):
        loss=lambda d:max(0,b-max(0,2*d-B*d**(1/3)))
        actual=fsum(v[t]**2*loss((t&~bits).bit_count()) for t in U)/tot
        d=max(d,actual/r)
        upper=r*fsum(x*loss(i.bit_count()) for u,t,p in bins for i,x in enumerate(u))
        le(actual,upper/(tot*len(V)**2))
    return c,d

if __name__=='__main__':
    for n in (1,2,3):
        items=fixtures(n)
        need(len(items)==(2,10,50)[n-1])
        q=[chk(x,t) for x in signs(n) for t in items]
        keep=[x for x in q if x is not None]
        print('n affine cells signs-times-cells positive-mass cases max tested ratios',
              n,len(items),len(q),len(keep),*['%.8g'%v for v in map(max,zip(*keep))])
    print('PASS. Exact projection, bin and Parseval tests. Noise and loss samples numerical.')
