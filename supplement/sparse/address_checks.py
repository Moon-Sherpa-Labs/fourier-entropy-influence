"""Per-site obstruction. Exact rational reconstructions on a small sign and parameter checks."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'sampling'))
from common import *


def sign(j):
    return (-1)**j.bit_count()

def family(k):
    M=1<<k
    def value(x):
        y=x&(M-1)
        if x&M:
            return 1-2*((x>>(k+1+y))&1)
        return (-1)**sum((y>>j)&(y>>(j+1))&1 for j in range(0,k,2))
    return [value(x) for x in cube(k+1+M)]

def step_cost(f,bits,out,bit):
    a=f
    for b,z in zip(bits,out):
        a=[3*u+z*a[x^b] for x,u in enumerate(a)]
    val=Fr(0)
    for x,u in enumerate(a):
        if x&bit:
            continue
        v=a[x^bit]
        if u or v:
            val+=Fr((u*u-v*v)**2,u*u+v*v)
    return val/(len(f)*20**len(bits))

def reference(k,sigma,bits,out,j):
    # Independent control and all-absent data likelihood calculation.
    M=1<<k
    control=2*M
    reports=[(b,z) for b,z in zip(bits,out) if b<control]
    scores=[1<<sum(z==sign(c&b) for b,z in reports) for c in range(control)]
    norm=sum(a*a for a in scores)
    prob=Fr(norm,control*5**len(reports))
    score=[0]*M
    for b,z in zip(bits,out):
        if b>=control:
            prob*=Fr(4 if z==1 else 1,5)
            score[b.bit_length()-k-2]-=z
    shift=max(0,-min(score))
    data=[1<<(t+shift) for t in score]
    ans=Fr(0)
    for x in range(control):
        # Last entry of sigma is the empty label.
        G=[sum(a*sign(c&x)*sig[c] for c,a in enumerate(scores)) for sig in sigma]
        v=G[j]*data[j]
        center=G[M]*(1<<(k//2+shift))
        for t in cube(M):
            if t&(1<<j):
                continue
            u=center+sum(G[b]*data[b]*sign(t&(1<<b)) for b in range(M) if b!=j)
            if u*v:
                ans+=Fr(4*u*u*v*v,u*u+v*v)
    return prob*ans/(control*2**(M-1)*2*M*norm*4**shift)

def address():
    k=2
    f=family(k)
    M=1<<k
    a=wht(f)
    need(total(weights(f))==(k//2+1)*len(f)**2)
    sigma=[]
    for j in list(range(M))+[None]:
        block=0 if j is None else 2*M<<j
        mag=len(f)//(2*(1<<(k//2))) if j is None else len(f)//(2*M)
        row=[a[block+c] for c in range(2*M)]
        need(all(abs(t)==mag for t in row))
        sigma.append([v//mag for v in row])
    need(sum(t!=0 for t in a)==2*M*(M+1))
    seq=[1,2,4,8,16,32,64]
    checked=0
    for bits,j in [([],0),([1,4,32,8],1),(seq[:-1],3),(seq,0),(seq+[4],2)]:
        cost=Fr(0)
        for out in product((1,-1),repeat=len(bits)):
            val=step_cost(f,bits,out,2*M<<j)
            need(val==reference(k,sigma,bits,out,j))
            cost+=val
            checked+=1
        need(0<=cost<=Fr(2,M))
        print('reports',len(bits),'data bit',j,'cost positive',cost>0)
    print('exact agreement on individual report histories',checked)

def exact():
    # Omitted bound on F/r in original draft evaluated at log(1/r)=10.
    need(Fr(14,25)+2>Fr(4,5)+(Fr(7,10)+5)/5)
    need(Fr(4,5)-Fr(14,25)==Fr(6,25))
    print('old small-r comparison insufficient at exp(-10), corrected slack 6/25 in ratio')
    need(Fr(9,128)<Fr(1,8))
    def holds(k,r):
        return 16*(k+1)*4**r<=5**r and 2*r<=k-4
    first=next(r for r in range(100) if holds(2*r+4,r))
    # (2r+7)*4 < (2r+5)*5 when r>=2.
    need(4*(2*first+7)<5*(2*first+5))
    print('first harmonic-envelope cycle',first,'and decreasing obstruction condition thereafter')
    need(not any(holds(64,r) for r in range(64)))
    print('k 64 no qualifying cycle, retained from first failed run')
    for k in (68,128,256,512,1024):
        r=next(m for m in range(k) if holds(k,m))
        need(holds(k,k//2-2))
        print('k',k,'cycles',r,'to',k//2-2,'per-site total over influence at least',
              Fr(k//2-1-r,8))
    # Single-control Bayes error by summing all binomial multiplicities.
    for r in range(80):
        err=sum(comb(r,j)*4**min(j,r-j) for j in range(r+1))
        need(err<=4**r)
    print('single-control binomial comparisons',80)

if __name__=='__main__':
    address()
    exact()
    print('PASS. All probability, coefficient and cost checks exact. Large k tests use formulas.')
