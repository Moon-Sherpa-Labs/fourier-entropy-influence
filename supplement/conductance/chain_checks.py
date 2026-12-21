"""Conditional entropy, arbitrary fields, and tree bounds. Small cases only."""
from core import *

L=2/sqrt(e)+sqrt(2*log(2))

def one(v,i,r):
    t=1<<i
    z=len(v)-1
    a,b=sect(v,z^t)
    h,g=vec_wht(a),vec_wht(b)
    goal=H(r)-(H(vec_weight(a))+H(vec_weight(b)))/2
    cost=z0=bound=0
    q=0
    for j,(a,b) in enumerate(zip(h,g)):
        s=(j%t)+2*(j//t)*t
        m=r[s]+r[s+t]
        need(m==2*(dot(a,a)+dot(b,b)))
        if not m:continue
        x=Fr(r[s+t],m)
        y=Fr(dot(a,a)-dot(b,b),m)
        need(y*y<=x*(1-x))
        q+=m*x
        cost+=m*binary(x)
        z0+=m*(log(2)-binary(Fr(1,2)+y))
        bound+=m*phi2(x)
    p=q/sum(r)
    need(4*q==len(v)*2*sum(vec_dist(v[x],v[x^t]) for x in range(len(v)) if not x&t))
    eq(goal,(cost+z0)/sum(r))
    le(goal,bound/sum(r))
    le(bound/sum(r),phi2(p))
    le(phi2(p),L*sqrt(p))
    le(z0/sum(r),2*p)

def parts(v):
    n=len(v).bit_length()-1
    allbits=len(v)-1
    raw=vec_weight(v)
    H0=H(raw)
    m=sum(raw)
    for i in range(n):one(v,i,raw)
    F={}
    I={}
    J={}
    for A in cube(n):
        rows=[vec_weight(x) for x in sect(v,A)]
        r=marginal(raw,A)
        need(r==[len(rows)*sum(col) for col in zip(*rows)])
        F[A]=sum(H(x) for x in rows)/len(rows)
        I[A]=Fr(total(r),m)
        J[A]=H(r)-F[A]
        le(0,J[A])
    for A in cube(n):
        B=allbits^A
        le(J[A],2*I[B])
        K=H(marginal(raw,A))+H(marginal(raw,B))-H0
        le(0,K)
        eq(H0-F[A]-F[B],J[A]+J[B]-K)
        le(H0-F[A]-F[B],2*I[allbits])
        for B in subsets(allbits^A):
            le(F[A|B],F[A]+F[B]+2*I[A|B])
    for k in range(1,n+1):
        # Equal weights on all k-subsets of n, total n/k.
        le(H0,sum(F[A] for A in cube(n) if A.bit_count()==k)/comb(n-1,k-1)
           +2*(n/k-1)*I[allbits])
    return 1<<n

def tree(v,rng):
    n=len(v).bit_length()-1
    scale=dot(v[0],v[0])
    c={}
    def expand(indices,bits):
        if not bits:return 0,Fr(0),Fr(0)
        b=rng.choice(bits)
        t=1<<b
        w=rng.choice([Fr(1,8),Fr(1,2),Fr(3,4),Fr(2),Fr(9)])
        ds=0
        m=len(indices)
        for x in indices:
            if x&t: continue
            y=x^t
            need((x,y) not in c)
            c[x,y]=w
            ds+=vec_dist(v[x],v[y])
        inc=phi2(Fr(ds,2*m*scale))
        en=w*ds/(m*scale)
        R=Fr(1,2)/w
        for bit in (0,t):
            sub=expand([x for x in indices if x&t==bit],[k for k in bits if k!=b])
            inc+=sub[0]/2
            en+=sub[1]/2
            R+=sub[2]/2
        return inc,en,R
    U,E,R=expand(cube(n),list(range(n)))
    need(len(c)==n*(1<<n)//2)
    need(E==sum(w*vec_dist(v[x],v[y]) for (x,y),w in c.items())/(scale*(1<<n)))
    need(R==sum(1/w for w in c.values())/(1<<n))
    le(H(vec_weight(v)),U)
    le(U,L*sqrt(E*R))
    le(U-E,L*L*R/4)

def main():
    count=ns=nv=0
    rng=Random(232)
    for n in range(4):
        for f in signs(n):
            v=[(x,) for x in f]
            count+=parts(v)
            tree(v,rng)
            ns+=1
    for n in range(1,6):
        for v in vec_cases(n,rng,24):
            count+=parts(v)
            tree(v,rng)
            nv+=1
    print(ns,'signs,',nv,'other unit fields,',count,'ordered splits including empty sides.')
    print('Exact partial Parseval and edge sums. Numerical entropy and trees, all uniform k-covers.')
    print('One exceptional vertex. n, tree bound / I, actual H / I, lower obstruction.')
    for n in (1,2,3,4,8,16,32,64):
        U=sum((2**(j-1))*phi2(2**(1-j)) for j in range(1,n+1))/n
        v=4*(2**n-1)/4**n
        H0=((0 if v==1 else -(1-v)*log1p(-v))+v*(2*n-2)*log(2))/(n*2**(1-n))
        le(H0,4*log(2)+2/n)
        le((n-1)*log(2)/2,U)
        print(n,'%.8f %.8f %.8f'%(U,H0,(n-1)*log(2)/2))

if __name__=='__main__':main()
