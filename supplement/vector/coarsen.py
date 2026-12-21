"""Exhaustive tests of the binary coarsening inequalities on small partitions."""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from math import log2,log
from random import Random

def need(flag,text):
    if not flag:
        raise ArithmeticError(text)

def walsh(a):
    a=list(a)
    d=1
    while d<len(a):
        for i in range(0,len(a),2*d):
            for j in range(i,i+d):
                a[j],a[j+d]=a[j]+a[j+d],a[j]-a[j+d]
        d*=2
    return a

def laws(k):
    # Restricted growth words enumerate unlabeled set partitions exactly once.
    def gen(t,r):
        if len(t)==k:
            yield t
        else:
            for j in range(r+1):
                yield from gen(t+(j,),max(r,j+1))
    yield from gen((0,),1)

@cache
def weight(m,a):
    # Integer weight in units 6^-m for complementary colorings taken together.
    b=min(a,m-a)
    d=m-2*b
    u,v=2,6
    for _ in range(d):
        u,v=v,6*v-6*u
    return 6**b*u

def hash_Q(A):
    return tuple(sum(v*v for v in col) for col in zip(*A))

def mass(Q):
    return sum(t*i.bit_count() for i,t in enumerate(Q))

def H(Q):
    norm=sum(Q)
    return sum(t*log2(norm/t) for t in Q if t)

@cache
def factor(Q):
    # Entropy times N^2 equals the base-two logarithm of this rational.
    n=sum(Q)
    bot=1
    for a in Q:
        if a: bot*=a**a
    return F(n**n,bot)

@cache
def binary(N,X):
    b=walsh(1 if X>>j&1 else 0 for j in range(N))
    return (b[0]**2+(N-b[0])**2,)+tuple(2*x*x for x in b[1:])

def check(labels,exact=True):
    N=len(labels)
    names=sorted(set(labels))
    k=len(names)
    if k==1: return
    A=[walsh(int(t==z) for t in labels) for z in names]
    Q=hash_Q(A)
    M=6**k
    Z=N*N
    need(sum(Q)==Z,'Parseval')
    D=Z-Q[0]
    G=D*D-sum(4*r[0]**2*s[0]**2 for i,r in enumerate(A) for s in A[:i])
    need((G==0)==(k==2),'strictness')
    weights=gap=0
    mean=[0]*N
    second=[0]*N
    entropy=best=0.
    exact_improved=False
    IQ=mass(Q)
    h=H(Q)
    for bit in range(1<<(k-1)):
        w=weight(k,bit.bit_count())
        weights+=w
        U={i for j,i in enumerate(names) if bit>>j&1}
        X=sum(1<<j for j,u in enumerate(labels) if u in U)
        R=binary(N,X)
        W=Z-R[0]
        need(W<=D,'coarsening')
        gap+=w*W*(D-W)
        for j in range(N):
            mean[j]+=w*R[j]
            second[j]+=w*R[j]**2
        e=mass(R)
        val=H(R)
        entropy+=w*val
        if e:
            best=max(best,val/e)
            if exact and not exact_improved and k>2:
                exact_improved=factor(R)**IQ>factor(Q)**e
    need(weights==M,'bias weights')
    need(6*gap>=M*G,'empty label gap')
    need(3*mean[0]==M*(2*Z+Q[0]),'empty label')
    need(all(3*mean[j]==M*Q[j] and 3*second[j]==M*Q[j]**2 for j in range(1,N)),'two moments')
    if exact and k>2:
        need(exact_improved,'strict rational log comparison')
    need(3*entropy/M+1e-8>=h+G/(4*Z*log(2)),'mean entropy diagnostic')
    need(best*IQ+1e-8>=h+G/(4*Z*log(2)),'gain diagnostic')

def main():
    for N in [2,4,8]:
        ct=Counter()
        for table in laws(N):
            check(table)
            ct[len(set(table))]+=1
        print(N,'vertices',sum(ct.values()),'partitions, counts by number of cells',dict(sorted(ct.items())),flush=True)
    rng=Random(11568)
    for _ in range(100):
        k=rng.randrange(3,10)
        check([rng.randrange(k) for i in range(32)],False)
    print('PASS. Strict improvement verified by integer powers through eight vertices.')
    print('100 larger samples. The two moments and empty-label gap use exact integer arithmetic.')
    print('Entropy gain including the explicit correction is a floating-point comparison.')

if __name__=='__main__':
    main()
