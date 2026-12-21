"""Integer partial Walsh sums at rational survival square roots."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'collars'))
from field import *

def logs(z):
    return log(z) if z>0 else 0.

def flow(v,a,b):
    # q=1-r, r=(a/b)^2. Residual tables from an integer-valued v.
    n=len(v).bit_length()-1
    N=len(v)
    norm=N*sum(map(wd,v))
    freq=vec_wht(v)
    r=Fr(a*a,b*b)
    q=1-r
    p=[Fr(wd(t),norm) for t in freq]
    I=sum(s.bit_count()*z for s,z in enumerate(p))
    for R in range(N):
        if R and not q:continue
        d=R.bit_count()
        u=[tuple(c*a**s.bit_count()*b**(n-s.bit_count()) if not R&s else 0
                 for c in freq[R|s]) for s in range(N)]
        m=sum(map(wd,u))
        fac=q**d/(norm*b**(2*n))
        prob=m*fac
        post={R|s:fac*wd(t) for s,t in enumerate(u) if wd(t)}
        # Compare against forward sampling directly.
        need(post=={s:z*q**d*r**(s.bit_count()-d) for s,z in enumerate(p)
                    if z and R&s==R})
        if not m:
            yield R,None
            continue
        x=vec_wht(u)
        need(sum(map(wd,x))==m*N)
        e=stats(x)
        j=fsum(eta(t) for t in e.i)
        B=0.
        for s,t,i in edges(n):
            f,g=x[s],x[t]
            h=diff(f,g)
            z=wd(h)/4
            if z==0:continue
            w=(wd(f)+wd(g))/2
            rho=(dot(h,f)*logs(wd(f))-dot(h,g)*logs(wd(g)))/4-z*log(z)
            l=z*log(w/z)
            le(l,rho)
            le(rho,l+2*z)
            B+=(rho-l)*2/(N*m)
        le(e.L,j)
        le(B,2*e.I)
        energy=sum(z*((s^R).bit_count()) for s,z in post.items())
        eq(prob*e.I,energy)
        yield R,SimpleNamespace(p=p,I=I,r=r,q=q,m=m,prob=prob,x=x,e=e,j=j,B=B,
                                post=post,energy=energy,n=n,N=N)

def ent_grad(v):
    # Half gradient terms in the direction N v. Output divided by the table mass.
    h=stats(v)
    hs=sum(s.bit_count()*eta(p) for s,p in enumerate(h.p))
    ts=0.
    for x,y,i in edges(h.n):
        a,b=v[x],v[y]
        k=diff(a,b)
        ts+=(dot(a,k)*logs(wd(a)*h.N/h.W)-dot(b,k)*logs(wd(b)*h.N/h.W))/(2*h.W)
    for i in range(h.n):
        z=child(v,i,True)[1]
        m=sum(map(wd,z))
        if m:
            e=stats(z)
            hs-=m*e.H/(2*h.W)
            ts-=m*e.T/(2*h.W)
    return hs,ts
