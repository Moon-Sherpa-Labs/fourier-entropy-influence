"""Principal families and exact integer realizations."""
from core import *

def analyze(f,m):
    B=1<<m
    data=len(f)//B
    g=[]
    for j in range(data):
        a=sum(f[j*B+u]*(-1)**u.bit_count() for u in cube(m))
        need(a%2==0)
        g.append(a//2)
    q,W,J,T=grid(g,m)
    w=weights(f)
    e=[w[i] for i in range(B-1,len(w),B)]
    need(e==[z*4 for z in weights(g)])
    need(m*q+W==Fr(sum((z.bit_count()+m)*r for z,r in enumerate(e)),len(f)**2))
    Idata=Fr(sum((i>>m).bit_count()*z for i,z in enumerate(w)),len(f)**2)
    direct=Fr(sum(f[i]!=f[i^(1<<k)] for i in range(len(f))
                  for k in range(m,len(f).bit_length()-1)),len(f))
    need(Idata==direct and J<=Idata)
    return g,q,W,J,T,Idata

def every(n):
    count=loose=0
    for f in signs(n):
        for mask in range(1,1<<n):
            m=mask.bit_count()
            # Move each tested set to the low bits.
            h=[None]*len(f)
            for i,z in enumerate(f):
                h[pick(i,mask)|(pick(i,(len(f)-1)^mask)<<m)]=z
            values,q,W,J,T,Id=analyze(h,m)
            need(sum(weights(f)[s] for s in cube(n) if s&mask==mask)==q*4**n)
            loose+=J<Id
            count+=1
    return count,loose

def realize(g,m):
    f=embed(g,m)
    result=analyze(f,m)
    need(result[0]==list(g) and result[3]==result[5])
    if min(g)>=0:
        need(f.count(-1)==sum(g))
        rows=1<<m
        N=len(f)
        data=[f[j::rows] for j in range(rows)]
        a=[weights(row) for row in data]
        p=weights(f)
        need(all(sum(p[t*rows:(t+1)*rows])==rows*sum(w[t] for w in a)
                 for t in range(N//rows)))
        v=1-p[0]/(N*N)
        r=1-sum(p[:rows])/(N*N)
        h=lambda x:eta(x)+eta(1-x)
        bound=h(r)+h(v)+(r+v)*m*L+fsum(H(w) for w in a)/rows
        le(H(p),bound)
        return 1
    return 0

if __name__=='__main__':
    for n in (1,2,3):
        print('n',n,'sign and nonempty fixed sets, strict variation comparisons',*every(n))
    num=positive=0
    for m,n in ((1,0),(1,1),(1,2),(2,1),(2,2),(3,1)):
        R=1<<(m-1)
        for g in product(range(-R,R+1),repeat=1<<n):
            positive+=realize(g,m)
            num+=1
    rng=Random(746)
    for m in (2,3,4,5):
        for n in (2,3,4):
            for zero in (0,1):
                R=1<<(m-1)
                g=[rng.randint(-R*zero,R) for _ in cube(n)]
                positive+=realize(g,m)
                num+=1
    print('constructed grid tables, nonnegative',num,positive)
    print('PASS. Exact rational moments and control realizations. Log estimates numerical.')
