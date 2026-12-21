"""Small signed partitions, derivative comparisons, exact fourth moments and sensitivity."""
from common29 import *

def scalar(c):
    def F(x):
        if x<=.5:return eta(x)
        return -x*x*log(x)-x*(1-x)*log((1-x)**2/x)
    def G(x):return 2*eta(1-x)-eta(x)
    def parts(m,b):
        if m==0:
            yield ()
            return
        for i in range(1,min(m,b)+1):
            for t in parts(m-i,i):
                yield (i,)+t
    for L in (4,8,16,24):
        for k in range(1,L):
            mu=k/L
            A=1-mu
            for v in parts(k,k):
                add=sum(F(t/L) for t in v)
                if mu>=.5:le(G(mu),add)
                for j in range(13):
                    B=mu*j/12
                    le(2*A*log1p(B/A),add-B*log(mu))
                    c['scalar splits']+=1
    for i in range(1,1001):
        x=.5+.5*(i-1)/1000
        le(G(x),F(x))
        for j in (0,.25,.5,.75,.99):
            y=(1-x)*j
            le(G(x+y)-G(x),eta(y))
            c['increment bounds']+=1

def T(g):
    w=weights(g)
    z=sum(w)
    return z/len(w)**2*H(w) if z else 0.

def stationary(h,b,c):
    # Test the integrated bound including L'(1), without assuming stationarity.
    N=len(h)
    f=[x+y for x,y in zip(h,b)]
    A=sum(x*x for x in h)/N
    B=sum(y*y for y in b)/N
    if not A or not B:return
    u=wht(f)
    v=wht(b)
    deriv=2*fsum(x*y/N**2*log((A+B)*N*N/x**2)
                 for x,y in zip(u,v) if x)
    c['endpoint zeros']+=sum(int(x==0 and y!=0) for x,y in zip(u,v))
    left=T(f)-T(h)
    le(left,deriv+2*A*log1p(B/A)-T(b))
    c['derivative inequalities']+=1
    if abs(deriv)<1e-12:c['stationary examples']+=1
    if left>2*A*log1p(B/A)-T(b)+1e-8:
        c['cannot drop derivative']+=1
        if c['cannot drop derivative']==1:print('nonstationary test',h,b,'derivative',format(deriv,'.7g'))

def sensitivity(v):
    N=len(v)
    return max(sum(q!=v[x^(1<<j)] for j in range(N.bit_length()-1)) for x,q in enumerate(v))

def fourth(field,copies,c):
    # Label the original parts by the component index and its signed value.
    N=len(field[0])
    k=len(field)
    p=[sum(w) for w in zip(*(weights(g) for g in field))]
    need(sum(p)==N*N)
    words=list(product(range(N),repeat=copies))
    parts=list(product(range(k),repeat=copies))
    U=[[prod(field[i][y] for i,y in zip(label,x)) for x in words] for label in parts]
    W=[wht(u) for u in U]
    M=len(words)
    q=[prod(p[y] for y in x) for x in words]
    need(sum(q)==M*M)
    z=[sum(y**4 for y in v) for v in zip(*W)]
    ids=[tuple(v) for v in zip(*field)]
    sm=sensitivity(ids)
    rows=tuple(zip(*U))
    w1=[0]*M
    w2=[0]*M
    hs=0.
    for g in product((-1,1),repeat=len(parts)):
        f=[sum(x*y for x,y in zip(row,g)) for row in rows]
        need(set(f)<={-1,1} and sensitivity(f)<=copies*sm)
        v=weights(f)
        for j,y in enumerate(v):
            w1[j]+=y
            w2[j]+=y*y
        hs+=H(v)
        c['product signs']+=1
    num=2**len(parts)
    need(w1==[num*y for y in q])
    need(w2==[num*(3*y*y-2*x) for x,y in zip(z,q)])
    c['exact label moments']+=M
    le(copies*H(p)-log(3),hs/num)
    le(hs/num,copies*H(p))
    c['signed partitions']+=1

def discrete(c):
    for n in range(1,4):
        for t in cube(n+1) if n==1 else range(1,2**(2**n)):
            if t==0:continue
            u=[int(t>>i&1) for i in cube(n)]
            x=sum(u)/len(u)
            if x==1:continue
            lower=eta(x) if x<=.5 else -x*x*log(x)-x*(1-x)*log((1-x)**2/x)
            le(lower,T(u))
            for h in (1,-1):
                for b in (1,-1):
                    for num in (1,2,3):
                        a=[h*(1-y)*par(i&3) for i,y in enumerate(u)]
                        v=[b*y*num/4 for y in u]
                        stationary(a,v,c)
            c['indicator estimates']+=1
    rng=Random(9213)
    for _ in range(320):
        f=[rng.randrange(-4,5) for _ in cube(4)]
        if 4 not in map(abs,f):f[0]=4
        h=[v/4 if abs(v)==4 else 0 for v in f]
        b=[v/4 if abs(v)<4 else 0 for v in f]
        stationary(h,b,c)
    # A partition with two complementing signs on two bits.
    for t in range(1,15):
        for mask in range(4):
            a=[int(t>>i&1) for i in cube(2)]
            h=[(1-z)*par(i&mask) for i,z in enumerate(a)]
            fourth([h,a],2,c)
    fourth([[1,0,0,-1],[0,1,0,0],[0,0,1,0]],2,c)
    fourth([[1,0],[0,1]],3,c)
    # At one copy both signs have zero entropy but a real table has positive T.
    need(all(T(g)==0 for g in signs(1)))
    eq(T((1,0)),log(2)/2)
    print('one-bit T(1,0)',format(T((1,0)),'.9g'),'sign maximum',0)

if __name__=='__main__':
    c=Counter()
    scalar(c)
    discrete(c)
    print('Kernel reduction',dict(c))
