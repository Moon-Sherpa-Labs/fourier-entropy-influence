"""Exact constants and numerical comparisons for CHAIN and MAXIMA."""
from common import *

def constants():
    z=Q(1,3)
    a=2*sum(z**(2*j+1)/(2*j+1) for j in range(5))
    b=a+2*z**11/(11*(1-z*z))
    C=Q(1443,1000)
    need(1/C<a<b<Q(25,36))
    t=sum(Q(1,1)*Q(1,fac) for fac in (1,1,2,6,24,120,720))
    need(C/t<Q(532,1000))
    for e,limit in ((Q(7,10),Q(392,1000)),(Q(3,4),Q(46125,100000))):
        y=C*sum(e**(2*j)/(2*j*(2*j-1)) for j in range(1,13))
        y+=C*e**26/(26*25*(1-e*e))
        need(y<limit)
    need(10**70<2**37*7**70 and 7**21<=2**59 and 16**9>2**4*9**9)
    need(10**7 > 2**10*3**7)
    for x in (0,Q(7,10)):
        need(-Q(335,1000)+Q(4,10)*Q(532,1000)+Q(4608,10000)*x*x-Q(196,1000)*x<0)
    for x in (Q(7,10),Q(3,4)):
        need(-Q(335,1000)+Q(41,100)*Q(37,100)+Q(72,100)*Q(82,100)**2*x*x-Q(1904,10000)*x<0)

def phi(e):
    return binary(e/2)+1-binary((1+sqrt(max(0,e*(2-e))))/2)

def data(f):
    n=len(f).bit_length()-1
    k=sum(f)
    N=len(f)
    a=walsh(f)
    p=[x*x for x in a]
    need(sum(p)==N*k)
    edges=badbits(f)
    m=sum(edges)/k
    b=log2(N/k)
    need(sum(p[j]*j.bit_count() for j in range(N))*2==N*sum(edges))
    h=H(p)
    return k,a,edges,b,m,h,m-b,h-b

@lru_cache(maxsize=5000)
def stats(f):
    k,a,edges,b,m,h,D,B=data(f)
    return b,m,h,D,B

def tests(f):
    n=len(f).bit_length()-1
    N=len(f)
    k,a,edges,b,m,h,D,B=data(f)
    below(0.,D)
    below(0.,B)
    below(B,3*D+(D*log2(n/D)/2 if D>0 else 0.))
    erasure=psi=gap=dsum=rhs=imb=0.
    for i in range(n):
        v=1<<i
        left,right=slices(f,i)
        r,s=sum(left),sum(right)
        p=min(r,s)/k
        e=edges[i]/k
        dlt=1-binary(p)
        g=e-dlt
        below(e*(1-e),g)
        # Entire child transforms independent of the parent.
        lc,rc=walsh(left),walsh(right)
        T=[j for j in range(N) if not j&v]
        need(all(a[j]==lc[u]+rc[u] and a[j+v]==lc[u]-rc[u] for u,j in enumerate(T)))
        child=[(count/k,stats(t)) for count,t in ((r,left),(s,right)) if count]
        cb,cm,ch,cd,ce=(sum(prob*row[idx] for prob,row in child) for idx in range(5))
        near(b-cb,dlt)
        near(m-cm,e)
        near(D-cd,g)
        F=E=0.
        for j in T:
            x,y=a[j],a[j+v]
            z=x*x+y*y
            if not z:continue
            E+=z*binary(y*y/z)/(N*k)
            F+=z*(1-binary((x+y)**2/(2*z)))/(N*k)
        near(E+F-2*dlt,B-ce)
        below(F,c*e)
        below(dlt,F)
        below(B-ce,phi(e)-2*dlt)
        below(phi(e)-2*dlt,eta(g)/2+3*g)
        if e>=.75:below(B-ce,26*g/7)
        erasure+=E
        psi+=F
        gap+=g
        dsum+=B-ce
        imb+=dlt
        rhs+=eta(g)/2+3*g
    below(erasure,h)
    below(imb,b)
    below(D,gap)
    near(dsum,erasure+psi-2*imb)
    below(dsum,rhs)
    return (B/D if D>1.e-10 else 0.), ((h+b)/m if m else 0.)

if __name__=='__main__':
    constants()
    print('Rational checks of all constants in CHAIN, and the four-bit sign witness.')
    mx=(0,0)
    num=0
    for i in range(1,1001):
        e=i/1000
        for j in range(51):
            p=.5-e*j/100
            delta=1-binary(p)
            g=e-delta
            below(phi(e)-2*delta,eta(g)/2+3*g)
            if g>1.e-9:
                mx=max(mx,((phi(e)-2*delta-eta(g)/2)/g,e))
            num+=1
    print('Scalar grid',num,'largest observed required additive factor %.8f at e %.4f'%mx)
    K=L=0.
    total=splits=0
    for n in range(5):
        M=1<<(1<<n)
        for i in range(1,M):
            ki,li=tests(table(n,i))
            K=max(K,ki)
            L=max(L,li)
        total+=M-1
        splits+=n*(M-1)
        below(K,L+2)
        below(L,max(2,K))
        print('through dimension',n,'K %.8f L %.8f'%(K,L))
    print('All nonempty sets',total,'one-bit comparisons',splits)
    rng=Random(78285)
    for i in range(72):
        n=5+i%5
        bias=(5,13,29,47,63,87,95)[i%7]
        f=[int(rng.randrange(100)<bias) for j in range(1<<n)]
        if not sum(f):f[0]=1
        tests(tuple(f))
    print('PASS. Also 72 sampled sets at 5-9 bits. Entropies and ratios rounded. No large-K maximizer tested.')
