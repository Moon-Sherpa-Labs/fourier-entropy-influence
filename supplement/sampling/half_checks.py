"""Recompute every orthogonal component by centering integer tables."""
from common import *

def project(f,words):
    points=list(product(*words))
    N=len(points)
    c={0:[f[x] for x in points]}
    for j,word in enumerate(words):
        m=len(word)
        for A in list(c):
            row=Counter()
            key=[x[:j]+x[j+1:] for x in points]
            for k,b in zip(key,c[A]):
                row[k]+=b
            b=c[A]
            c[A]=[row[k] for k in key]
            c[A+(1<<j)]=[m*z-a for z,a in zip(b,c[A])]
    p=[sum(z*z for z in c[A]) for A in cube(len(words))]
    need(sum(p)==N**3)
    for i,x in enumerate(points):
        need(sum(a[i] for a in c.values())==N*f[x])
    return [Fr(x,N**3) for x in p], [fsum(phi(z/N) for z in c[A])/N for A in range(len(p))]

def thin(p,lost):
    v=[0]*len(p)
    for A,w in enumerate(p):
        if not w:
            continue
        for T in subsets(A):
            v[T]+=w*lost**(A^T).bit_count()*(1-lost)**T.bit_count()
    return v

def masks(f,words,choices):
    pp=Counter()
    G=G2=0.
    n=0
    for sel in product(*choices):
        p,t=project(f,sel)
        for i,z in enumerate(p):
            pp[i]+=z
        G+=fsum(t)
        G2+=fsum(x for i,x in enumerate(t) if i.bit_count()>=2)
        n+=1
    p0,g0=project(f,words)
    V=total(p0)
    D=V-1+p0[0]
    alpha=Fr(1,len(words[0])-1)
    q=1-alpha
    avg=thin(p0,alpha)
    need(all(pp[i]==n*z for i,z in enumerate(avg)))
    need(total(avg)==q*V and total(avg)-1+avg[0]<=q*D)
    l=log(len(words[0]))
    le(q*fsum(g0)-alpha*(4+log(8)+l)*V,G/n)
    le(q*fsum(x for i,x in enumerate(g0) if i.bit_count()>=2)-alpha*(194+18*l)*D,G2/n)
    return n

def scalar(vals,a):
    m=len(vals)
    b=[m*x-sum(vals) for x in vals]
    s=Fr(sum(x*x for x in b),m)
    alpha=Fr(1,m-1)
    rows=list(combinations(range(m),m//2))
    Z=[Fr(2*sum(b[i] for i in c),m) for c in rows]
    need(sum(Z)==0 and sum(z*z for z in Z)==alpha*s*len(Z))
    for i in range(m):
        v=[z for z,c in zip(Z,rows) if i in c]
        need(sum(v)==alpha*b[i]*len(v) and sum(z*z for z in v)==alpha*s*len(v))
    start=phi(a)+fsum(phi(x) for x in b)/m
    end=fsum(phi(a+z)+2*fsum(phi(b[i]-z) for i in c)/m
             for z,c in zip(Z,rows))/len(rows)
    loss=alpha*s*(4+log(8)+log(1+a*a/s)) if s else 0.
    le(start-end,loss)
    return start-end

def sample(f,words):
    p,g=project(f,words)
    r=len(words)
    m=len(words[0])
    V=total(p)
    D=V-1+p[0]
    nu=thin(p,Fr(1,2))
    # Collect the actual probabilities. Repeated words are allowed.
    tot=Counter()
    ent=Counter()
    n=0
    cells=[list(product(w,repeat=2)) for w in words]
    look=[[z>>i&1 for i in range(r)] for z in cube(r)]
    for pair in product(*cells):
        out=tuple(f[tuple(a[t] for a,t in zip(pair,bits))] for bits in look)
        w=weights(out)
        for i,x in enumerate(w):
            tot[i]+=x
            ent[i]+=eta(x/4**r)
        n+=1
    need(all(tot[t]==p*n*4**r for t,p in enumerate(nu)))
    need(total(nu)==V/2)
    le(fsum(eta(float(x)) for x in p)+log(2)*V,2*fsum(eta(float(x)) for x in nu))
    mix=fsum(eta(float(x))-ent[t]/n for t,x in enumerate(nu) if t.bit_count()>=2)
    le(0,mix)
    le(mix,2*(3+log(m))*D)
    le(fsum(eta(float(x)) for t,x in enumerate(nu) if t.bit_count()==2),(22+2*log(m))*D)
    return n

def main():
    rng=Random(29357)
    cases=0
    for b in product((-1,0,1),repeat=4):
        for a in (0,1,9,-100):
            scalar(b,a)
            cases+=1
    for m in (6,8,10):
        for _ in range(40):
            scalar([rng.randrange(-30,30) for _ in range(m)],rng.randrange(-60,61))
            cases+=1
    print('Scalar cases',cases,'with exact conditional moments and numerical Taylor comparisons.')
    count=0
    pairs=0
    draws=0
    for m,r,num in [(4,1,0),(8,1,0),(4,2,40),(4,3,15),(8,2,3)]:
        words=[tuple(range(m))]*r
        grid=list(product(*words))
        choices=[list(combinations(word,m//2)) for word in words]
        tables=product((-1,1),repeat=m) if not num else (
            tuple(rng.choice((-1,1)) for _ in grid) for i in range(num))
        for v in tables:
            f=dict(zip(grid,v))
            count+=1
            draws+=masks(f,words,choices)
            pairs+=sample(f,words)
    print('Product signs',count,'including all one-coordinate signs on 4 and 8 symbols.')
    print('All independent half selections',draws,'all ordered independent pairs',pairs)
    print('Exact mean label, influence and excess calculations. Entropy checks in nats.')
    for a,b,cap in [(4,1,6.4),(194,18,184)]:
        # k+3 in the first comparison.
        offset=3 if a==4 else 0
        l=Fr(694,1000)
        need(sum(l**n/prod(range(1,n+1)) for n in range(6))>2)
        u=sum((a+(k+offset)*b*l)/(2**k-2) for k in range(2,9))
        u+=(a+(10+offset)*b*l)/255
        need(u<Fr(str(cap)))
        print('Rational series upper bound',u,'below',cap)

if __name__=='__main__':
    main()
