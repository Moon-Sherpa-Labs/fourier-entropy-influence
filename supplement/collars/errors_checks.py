"""Check also nonsymmetric outputs and overlapping or repeated centers."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'leveled'))
from walklib import *

def activity(b,r):
    return max(sum(a!=b[x^(1<<i)] for i in range(r)) for x,a in enumerate(b))

def verify(b,r,C,q,L,D):
    J=q+L
    B=[comb(r,j) for j in range(r+1)]
    U=cube(r)
    layers=[[[x for x in U if (x^c).bit_count()==j] for j in range(J+1)] for c in C]
    counts=[sum((x^c).bit_count()<=J for c in C) for x in U]
    o=[sum(counts[x]>1 for p in layers for x in p[j]) for j in (q,J)]
    p=[[sum(b[x]<0 for x in l) for l in ls] for ls in layers]
    for a in p:
        for j in range(q,J):
            need((j+1)*a[j+1]>=(r-j-D)*a[j])
    gamma=prod(Fr(r-j-D,r-j) for j in range(q,J))
    start=Fr(sum(a[q] for a in p),len(C)*B[q])
    end=Fr(sum(a[J] for a in p),len(C)*B[J])
    need(end>=gamma*start)
    dist=[min((x^c).bit_count() for c in C) for x in U]
    bad=sum((s<0 and j>=J) or (s>0 and j<=q) for j,s in zip(dist,b))
    overlap=Fr(o[0],len(C)*B[q])+Fr(o[1],len(C)*B[J])
    if B[J]>=B[q]:
        lower=len(C)*B[q]*(1-start+end-overlap)
        need(bad>=lower>=len(C)*B[q]*(gamma-overlap))
    return int(any(o)),int(0<gamma-overlap),int(bad==0)

def layers():
    rng=Random(25207)
    tot=Counter()
    for r,q,L in [(3,0,2),(4,0,2),(5,1,2),(6,1,2),(7,1,4),(8,2,2)]:
        C=[(0,),(0,0),(0,1),(0,(1<<r)-1),(1,4,7)]
        bsets=list(signs(r)) if r==3 else []
        for _ in range(15):
            k=rng.randrange(r-q-L+1)
            base=[rng.choice((-1,1)) for i in cube(k)]
            bsets.append([base[x%len(base)] for x in cube(r)])
        bsets.extend([[1]*(1<<r),[-1]*(1<<r)])
        for b in bsets:
            D=activity(b,r)
            if D>r-q-L:
                tot['out of range']+=1
                continue
            for cs in C:
                o,p,z=verify(b,r,cs,q,L,D)
                tot.update({'comparisons':1,'overlap':o,'positive':p,'error free':z})
    print('Exact slice tests',dict(sorted(tot.items())))

def ratios():
    cases=0
    for r in range(3,100):
        for J in range(2,r//2+1):
            for q in (0,J//2,J-2):
                B=comb(r,q)
                V=sum(comb(r,j) for j in range(J+1))
                need(Fr(B,V)>=Fr(q+1,r)**(J-q)/(r+1))
                h=r//2-q
                if (4*h+4)*2<=r:
                    le(-log(r+1)-8*h*(h+1)/r,log(B)-r*log(2))
                cases+=1
    print('Binomial comparisons',cases)
    for l in [6,9,12,18,24,30,36]:
        d=10**l
        M=10**(l//2) if l%2==0 else ceil(sqrt(d))
        r=floor(20*M*M*log(d))
        L=2*M
        D=5*d
        J=floor(r/2-sqrt(r)*log(d)**.75)
        h=r//2-J+L
        need(3*(J-L)>=r and 4*D<=r and (4*h+4)*2<=r)
        loglb=-log(2*(r+1))-8*h*(h+1)/r-4*L*D/r
        print('K=5 d=10^%d indicative -ln lower bound over sqrt(d)/ln d'%l,round(-loglb*log(d)/sqrt(d),6))

if __name__=='__main__':
    layers()
    ratios()
