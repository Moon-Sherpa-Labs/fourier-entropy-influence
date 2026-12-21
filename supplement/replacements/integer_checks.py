"""Absolute overlap, signed derivatives of integer tables and rare-block truncations."""
from common29 import *

def integer(f,g,c):
    a=wht(f)
    b=wht(g)
    N=len(a)
    n=N.bit_length()-1
    z=sum(x*x for x in g)
    if z==0:
        c['zero controls']+=1
        return
    s=sqrt(z/N)
    c['tables']+=1
    c['subunit norms']+=int(z<N)
    for k in range(1,n+1):
        W=Fr(sum(comb(size(i),k)*w*w for i,w in enumerate(b)),N*N)
        for D in range(k,n+1):
            good=[i for i in cube(n) if k<=size(i)<=D and a[i] and b[i]]
            if not good:continue
            scores={i:abs(a[i]*b[i]) for i in good}
            mass=sum(scores.values())
            l=log(N*N/max(a[i]**2 for i in good))
            u=log(N*N*s/mass)
            c['strict cancellation']+=int(abs(sum(a[i]*b[i] for i in good))<mass)
            le(0,u)
            nu=Counter()
            for i,q in scores.items():
                for T in subsets(i):
                    if size(T)==k:nu[T]+=q/(mass*comb(size(i),k))
            h=H(nu.values())
            le(k/D*(l-2*u-log(D-k+1)),h)
            rs=rt=0.
            for T,x in nu.items():
                B=sum(y*y for i,y in enumerate(b) if i&T==T)
                A=sum(y*y for i,y in enumerate(b) if i&T==T and size(i)<=D)
                rs-=x*log(B/N/z)
                rt-=x*log(A/N/z)
                for j in [2,3,5]:
                    # r*^j <= (2j-1)^{(D-k)j} (4^k s^2)^{j-1} r^{2j-1}
                    need(A**j*(N*z)**(j-1)*N**(j-1)<=
                         (2*j-1)**((D-k)*j)*(4**k*z)**(j-1)*B**(2*j-1))
                    c['exact derivatives']+=1
            le(rt,h+2*u)
            le(h,log(W*N/z)+rs)
            for j in [2,3,5]:
                alpha=1-1/j
                rhs=(1+alpha)*log(W)-2*log(s)+2*u+(D-k)*log(2*j-1)+alpha*k*log(4)
                le(alpha*k/D*(l-2*u-log(D-k+1)),rhs)
                c['overlap bounds']+=1

def truncations(c):
    for r,m in [(2,4),(3,3),(4,2)]:
        n=r*m
        for phi in [tuple(par(y) for y in cube(m)),tuple((-1)**int(y!=0) for y in cube(m))]:
            coeff={s:sum(par(s^t)*phi[t] for t in subsets(s)) for s in cube(m)}
            a=[gateword(i,m,r) for i in cube(n)]
            for d in range(m+1):
                v=[sum(coeff[s] for s in subsets(t) if size(s)<=d) for t in cube(m)]
                for t,w in enumerate(v):
                    if size(t)<=d:need(w==phi[t])
                    else:need(abs(w-phi[t])<=3**size(t))
                g=[v[t] for t in a]
                need(all(not z or size(s)<=r*d for s,z in enumerate(wht(g))))
                c['integer truncations']+=1
    for m,r in [(40,5),(60,6),(300,8),(480,8)]:
        d=ceil(36*e*m/2**r)
        if d>=m:continue
        num=0
        for z in range(d+1,m+1):
            value=sum((-2)**a*comb(z,a) for a in range(d+1))
            num+=comb(m,z)*(2**r-1)**(m-z)*(value-(-1)**z)**2
        need(num*3*4**d<=2**(m*r))
        c['nonempty exact binomial tails']+=1

if __name__=='__main__':
    rng=Random(29519)
    c=Counter()
    for n in (1,2,3):
        for g in product((-1,0,1),repeat=2**n):
            f=[rng.choice((-1,1)) for i in cube(n)]
            integer(f,g,c)
    for n in (3,4,5):
        for _ in range(48):
            f=[rng.choice((-1,1)) for i in cube(n)]
            g=[rng.randrange(-9,10) for i in cube(n)]
            integer(f,g,c)
    truncations(c)
    print('Integer overlap and truncated counts',dict(c))
