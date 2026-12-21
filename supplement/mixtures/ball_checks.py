"""Tests for products of translated Hamming balls and exact small-dimensional ratios."""
from mixture_checks import *
from large_checks import log_int
from optimum import deficit
from tilt_cert import margins as standard_margins

def ball(n,x,r):
    return tuple(1-2*((x^z).bit_count()<=r) for z in cube(n))
def value(f):
    # Entropy = log2(A/B) / N^2. Influence = d/N^2.
    w=weights(f)
    d=total(w)
    need(d==len(f)*influence(f))
    return sum(w)**sum(w),prod(a**a for a in w),d
def better(reference,f):
    a,b,d=reference
    x,y,i=value(f)
    need(i>0)
    z=a**i*y**d-b**i*x**d
    return (z>0)-(z<0)

def check_small():
    for n in range(1,4):
        tested=won=0
        ref=value(ball(n,0,0))
        for f in signs(n):
            if min(f)==max(f):
                continue
            gap=better(ref,f)
            need(gap>=0 and (gap==0)==(min(f.count(1),f.count(-1))==1))
            tested+=1
            won+=gap==0
        print('n',n,'all nonconstant signs',tested,'one-point optima',won)
    # At n=3,r=1, even the bound with R=1 is above the one-point target.
    lo,hi=log_int(Fr(2))
    l3,u3=log_int(Fr(3))
    price=(Fr(9,4)*(l3-Fr(2,3)*hi)+Fr(2,3)+1)*Fr(2,3)
    point=(Fr(9,16)*(4*hi-2*l3)+Fr(7,4)*hi)*Fr(4,3)
    need(price>point)
    r,u,v,_=list(standard_margins(3))[1]
    a,b=deficit(3)
    need((r,3*u,v,a,b)==(1,1291415050715664,422212465065984,220418216639324,70368744177664))
    need(3*u*b<a*v)
    print('n=3 r=1 one-point test fails as predicted, exact rational comparison confirmed.')

def check_balls(n,k):
    N=1<<n
    cuts=[]
    used=set()
    # Representatives up to complementation. Check every nonconstant ball.
    for x in cube(n):
        for r in range(n):
            f=ball(n,x,r)
            canon=tuple(f[0]*a for a in f)
            if canon in used:
                continue
            used.add(canon)
            changes={(i,y) for i in range(n) for y in cube(n) if f[y]!=f[y^(1<<i)]}
            need(len(changes)==2*(n-r)*comb(n,r))
            need(all(sum(i==j for j,y in changes)*n==len(changes) for i in range(n)))
            cuts.append((canon,changes,1-Fr(sum(f),N)**2))
    def R(v):
        return v*(1-log(v)) if v else 0
    ref=H(weights(cuts[0][0]))/len(cuts[0][1])
    cnt=disjoint=0
    for rows in combinations(cuts,k):
        cnt+=1
        g=tuple(prod(t) for t in zip(*(z for z,A,v in rows)))
        edges=Counter(y for z,A,v in rows for y in A)
        T=sum(edges.values())
        If=influence(g)
        need(If==T-2*sum(h//2 for h in edges.values()))
        need((T==If)==(max(edges.values())==1))
        disjoint+=T==If
        v=1-Fr(sum(g),N)**2
        need(v<=sum(t for z,A,t in rows))
        le(H(weights(g)),T*ref)
        need(H(weights(g))<T*ref-1e-10)
        if n>=3:
            le(2*(k-1)*float(cuts[0][2])*L,sum(R(float(t)) for z,A,t in rows)-R(float(v)))
    print('n',n,'distinct ball cuts',len(cuts),'length',k,'lists',cnt,'edge disjoint',disjoint)

if __name__=='__main__':
    check_small()
    for n in range(2,6):
        check_balls(n,2)
        if n<=4:
            check_balls(n,3)
    f=[1-2*(x in (0,1)) for x in cube(3)]
    g=[1-2*(x in (0,3)) for x in cube(3)]
    need(influence(f)==8 and influence(g)==12)
    eq(H(weights(f)),2*L); eq(H(weights(g)),2*L)
    print('Three-bit singleton products, adjacent I=1 and distance two I=3/2, both H_bits=2.')
    # Rejected product-review assertions, all on four bits.
    a=ball(4,0,0); b=ball(4,3,0); c=ball(4,0,1)
    def boundary(g):
        return {(x,x^i) for x in cube(4) for i in bits(15) if x<(x^i) and g[x]!=g[x^i]}
    need(len(boundary(a))==4 and len(boundary(c))==12)
    need(not boundary(a)&boundary(c) and not boundary(a)&boundary(b))
    p=tuple(x*y for x,y in zip(a,b))
    need(Fr(sum(p),16)==Fr(3,4)!=Fr(sum(a)*sum(b),256)==Fr(49,64))
    need(1-Fr(sum(p),16)**2==Fr(7,16)>Fr(15,64)==1-Fr(sum(a),16)**2)
    need(influence(tuple(x*x for x in a))==0<influence(a))
    need(influence(tuple(x*y for x,y in zip(a,c)))==32)
    print('Four-bit review failures: singleton boundary 4, next concentric boundary 12, intersection 0.')
    print('Disjoint singleton boundaries, mean of product 3/4 vs product of means 49/64.')
    print('PASS. Exact edge counts, exact tiny ratios and numerical product entropy comparisons.')
