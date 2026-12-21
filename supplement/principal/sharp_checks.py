"""Direct selector probabilities, signed indicators, and the rare-band calculations."""
from core import *
from math import tanh

def bands(k,d):
    return [int(0<=sqrt(d)*(k-2*i)/sqrt(k)-2*d<=1) for i in range(k+1)]

def radial_case(k,d):
    N=1<<k
    # Give endpoints a direct integer test, avoiding square-root rounding.
    B=[int(k-2*i>=0 and k*(2*d)**2<=d*(k-2*i)**2<=k*(2*d+1)**2) for i in range(k+1)]
    q,E,J,Hb,T,Tp,X,raw=radial(B)
    U=[comb(k,i)*x*x for i,x in enumerate(raw)]
    t=-log(q)
    le(4*q*sqrt(d*k),4*E)
    l=d**(1/3)
    event=fsum(u/sum(U) for a,u in enumerate(U) if a<d-l/5)
    z=fsum(u/sum(U)*max(0,t-2*a) for a,u in enumerate(U))
    m=fsum(u/sum(U)*exp(-5*(a-d)/l) for a,u in enumerate(U))
    # Numerical low-moment Cauchy check at this fixed d,k.
    lo=fsum(u/sum(U)*exp(-2.5*(a-d)/l) for a,u in enumerate(U))
    hi=fsum(u/sum(U)*exp(-10*(a-d)/l) for a,u in enumerate(U))
    le(m,sqrt(e)*lo+sqrt(event*hi))
    return t,event*l,z,m*l

def gaussian(d,s):
    l=d**(1/3)
    rho=exp(-s/l)
    N=60
    g=[(j+.5)/N for j in range(N)]
    b0=fsum(exp(-2*x-x*x/(2*d)) for x in g)/N
    y=fsum(exp(-2*(x+u)/(1+rho)-(x+u)**2/(4*d*(1+rho))
                -(x-u)**2/(4*d*(1-rho))) for x in g for u in g)/N**2
    val=l*exp(s*d/l-2*d*tanh(s/(2*l)))/sqrt(2*pi*d*(1-rho**2))*y/b0
    return val

def D(s):
    return exp(s**3/12)/sqrt(4*pi*s)*(1-exp(-1))**2/((1-exp(-2))/2)

def selector(k,d,centers):
    n=len(centers)
    K=1<<k
    A=bands(k,d)
    sets=[[A[(x^r).bit_count()] for x in cube(k)] for r in centers]
    ref=weights(sets[0])
    need(all(weights(z)==ref for z in sets))
    masks=[sum(1<<i for i,z in enumerate(sets) if z[x]) for x in cube(k)]
    J=[(z&-z).bit_length() for z in masks]
    cells=[[int(t==i) for t in J] for i in range(1+n)]
    counts=[sum(v) for v in cells]
    V=sum(counts[1:])
    B=n*sum(sets[0])
    W=[weights(z) for z in cells]
    TW=[sum(a) for a in zip(*W)]
    need(sum(TW)==K*K)
    dist=fsum(abs(x/(V*K)-y/(B*K)) for w in W[1:] for x,y in zip(w,ref))/2
    le(dist,2*sqrt((B-V)/B))
    Dstar=skips=jump=0
    for x in cube(k):
        for i in range(k):
            y=x^(1<<i)
            union=masks[x]|masks[y]
            crosses=(masks[x]^masks[y]).bit_count()
            Dstar+=crosses
            skips+=crosses*(union.bit_count()>1)
            jump+=J[x]!=J[y]
    need(Dstar==sum(influence(z) for z in sets))
    need(jump>=Dstar-skips and 2*total(TW)==jump*K)
    # Full transform from the selector identity, then compare directly.
    F=[1 if not J[y] else 1-2*((x>>(J[y]-1))&1) for x in cube(n) for y in cube(k)]
    w=weights(F)
    need([w[:K]]+[w[K*(1<<i):K*((1<<i)+1)] for i in range(n)]==
         [[x*4**n for x in z] for z in W])
    eq(total(w)/sum(w),V/K+jump/(2*K))
    u=fsum(z/(K*K)*(k*(eta(a.bit_count()/k)+eta(1-a.bit_count()/k)))
           for a,z in enumerate(TW))
    le(u,Dstar/K)
    v=1-TW[0]/(K*K)
    le(v,2*V/K)
    le(H(w),u+eta(v)+eta(1-v)+v*log(k)+H(counts))
    for h in (1.1,2,4):
        bad=lambda i,a: n*W[i][a]>h*TW[a]
        r=fsum(ref[a]/(B*K) for i in range(1,n+1) for a in cube(k) if bad(i,a))
        le(r,1/h)
        actual=fsum(W[i][a]/(V*K) for i in range(1,n+1) for a in cube(k) if bad(i,a))
        le(actual,r+dist)
    return B-V,skips,dist

if __name__=='__main__':
    need(D(5)/2>2*sqrt(e)*D(2.5))
    for s in (2.5,5.,10.):
        print('s',s,'scaled Gaussian at d=8,512,32768 and limiting constant',
              *['%.8g'%gaussian(d,s) for d in (8,512,32768)],'%.8g'%D(s))
    print('k d log inverse mass, scaled lower probability, deficit, scaled M(5)')
    for k,d in ((32,1),(64,3),(128,5),(256,10),(512,16),(768,24)):
        print(k,d,*['%.8g'%v for v in radial_case(k,d)])
    rng=Random(199)
    for k,d in ((6,1),(7,1),(8,1),(9,1),(10,2)):
        z=[selector(k,d,q) for q in ([0,0,0],[0,1,3],[0,3,4,7],
                                     [rng.randrange(1<<k) for _ in range(4)])]
        print('four selectors, k',k,'sum lost vertices, obscured crossings, max TV',
              sum(x for x,y,t in z),sum(y for x,y,t in z),round(max(t for x,y,t in z),8))
    print('PASS. Finite signs and integer spectra. Moment, entropy and limit comparisons numerical.')
