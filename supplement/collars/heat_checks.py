"""Check the reduced walk against full integer Laplacian powers."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'leveled'))
from walklib import *

def sign(x):
    return 1-2*(x.bit_count()%2)

def bent(a,r):
    return sign(sum((1<<i) for i in range(0,r,2) if (a>>i)&3==3))

def controls(x,r):
    M=1<<r
    y=x%M
    a=y^((x>>r)%M)
    u,v=(x>>(2*r))&1,(x>>(2*r+1))&1
    return a+(u^v)*M,sign(y)*(-1)**u,x>>(2*r+2)

def fval(ctrl,r):
    z,p,data=ctrl
    M=1<<r
    return p*(bent(z,r)*sign(data&1) if z<M else sign(data&(1<<(z-M+1))))

def parts(r,L,e,i):
    # f * chi indexed by L,e and data bit i, w=0.
    M=1<<r
    d=defaultdict(lambda:[0]*(2*M))
    for z in range(2*M):
        j=0 if z<M else 1+z-M
        d[(1<<i)^(1<<j)][z]=sign(z&(L+e*M))*(bent(z,r) if z<M else 1)
    return d

def LJ(r,J):
    M=1<<r
    A=rate(r+1,{(x,y) for x,y,i in edges(r+1)})
    for z in range(2*M):
        j=0 if z<M else 1+z-M
        A[z][z]+=2*(J.bit_count()-((J>>j)&1))
    return A

def full():
    r=2
    M=1<<r
    n=M+2*r+3
    N=1<<n
    coord=[controls(x,r) for x in cube(n)]
    f=[fval(c,r) for c in coord]
    nbs=[[x^(1<<i) for i in range(n) if f[x]==f[x^(1<<i)]] for x in cube(n)]
    need(all(len(l)==n-r-2 for l in nbs))
    p=weights(f)
    need(sum(p)==N*N and not p[0])
    eq(H(p),log(4)+1.5*log(M))
    groups=Counter()
    reduced={J:LJ(r,J) for J in cube(1+M) if J.bit_count() in (0,2)}
    ED={J:eigen(A) for J,A in reduced.items()}
    T=log(M)
    times=(0.,T/96,T/2,T)
    avg=[0.]*len(times)
    compares=0
    for L,e,i in product(cube(r),(0,1),range(M+1)):
        s=(M-1-L)+(L<<r)+(1<<(2*r+e))+(1<<(2*r+2+i))
        need(p[s]*4*M*(M if i else 1)==N*N and s.bit_count()==r+2)
        groups[int(i>0)]+=1
        chi=[sign(x&s) for x in cube(n)]
        h=chi
        d=parts(r,L,e,i)
        measure=[]
        for J,v in d.items():
            D,V=ED[J]
            if J:le(2,min(D))
            measure.extend((lam,dot(a,v)**2/(2*M)) for lam,a in zip(D,V))
        for power in range(6):
            by_reduction=[a*sum(v[z]*sign(J&data) for J,v in d.items())
                          for a,(z,phase,data) in zip(f,coord)]
            need(by_reduction==h)
            moment=dot(chi,h)/N
            eq(moment,fsum(mu*(lam**power) for lam,mu in measure))
            compares+=1
            h=[len(nb)*x-sum(h[y] for y in nb) for x,nb in zip(h,nbs)]
            d={J:[dot(row,v) for row in reduced[J]] for J,v in d.items()}
        for k,t in enumerate(times):
            den=fsum(mu*exp(-lam*t) for lam,mu in measure)
            der=fsum(lam*mu*exp(-lam*t) for lam,mu in measure)/den
            avg[k]+=p[s]*der/N**2
            le(p[s]/N**2,den)
            if i:
                le(exp(-48*t)/(8*M),den)
                if t==T:le(den,2/M**2)
    need(groups=={0:2*M,1:2*M**2} and sum(groups.values())==sum(z>0 for z in p))
    print('Full n=11, degree',r+2,'w and x labels',groups[0],groups[1],
          'vector comparisons',compares,'entries',compares*N)
    print('Numerical mean b prime at 0,T/96,T/2,T',*[round(a,8) for a in avg])

def projection():
    for r in (2,4):
        M=1<<r
        need(all(t*t==M for t in wht([bent(a,r) for a in range(M)])))
        # Use a smaller diagnostic threshold to get a nonempty high subspace.
        for R in (5,48):
            high=0
            for j in range(M):
                A=LJ(r,1+(2<<j))
                v=[1]*M+[0]*M
                need(dot(v,[dot(row,v) for row in A])==3*M)
                D,V=eigen(A)
                high+=sum(z>R for z in D)
                rest=[sum(a*dot(col,v) for col,a,lam in zip(V,row,D) if lam>R)
                      for row in zip(*V)]
                le(dot(rest,rest)/M,3/R)
                obs=[dot(rest[:M],[bent(a,r)*sign(a&L) for a in range(M)])/M
                     for L in range(M)]
                le(dot(obs,obs),dot(rest,rest)/M)
                bad=sum(abs(z)>1/(2*sqrt(M)) for z in obs)
                le(bad,12*M/R)
            print('r, R, total omitted dimensions over all j',r,R,high)

def formulas():
    for r in range(2,34,2):
        M=1<<r
        T=log(M)
        le((r+1)/M**2,log(4))
        if r>=16:
            for j in range(17):
                t=T*j/(96*16)
                le(T/4,T-48*t-log(16))
    for d in [10**6,10**12,10**18,10**24,10**36]:
        for j in range(101):
            t=log(d)*j/19200
            r=2*ceil(max(16,96*t/log(2))/2)
            M=1<<r
            k,tail=divmod(d,r+2)
            need(k*(M+2*r+3)+tail<=d*d)
            le(96*t,log(M))
            le(r+2,150*(1+t))
            le(1/(4000*(1+t)),3*k/(32*d))
    print('Scalar estimates for even r=2..32, padding and coefficient at 505 pairs d,t')

if __name__=='__main__':
    full()
    projection()
    formulas()
