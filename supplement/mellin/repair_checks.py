"""Active pair discrepancy and corrected comparison. Single-thread, standard library."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'sampling'))
from common import *

def active(vals):
    m=len(vals)
    alpha=Fr(1,m-1)
    q=1-alpha
    b=[m*x-sum(vals) for x in vals]
    s=Fr(sum(x*x for x in b),m)
    halves=list(combinations(range(m),m//2))
    zs=[Fr(2*sum(b[i] for i in h),m) for h in halves]
    norm=2/(m*len(halves))
    ss=0
    left=[]
    for i,x in enumerate(b):
        z=[a for a,h in zip(zs,halves) if i in h]
        need(2*len(z)==len(halves))
        need(sum(z)==len(z)*x*alpha and sum(y*y for y in z)==len(z)*s*alpha)
        for y in z:
            ss+=(x-y)**2
            left.append(float(x-y))
    need(2*ss==m*len(halves)*q*s)
    c=1+log(4)
    le(q*fsum(phi(x) for x in b)/m-alpha*c*s,norm*fsum(phi(t) for t in left))
    if s:
        den=sqrt(s)
        e=fsum(phi(x/den) for x in b)/m
        l=norm*fsum(phi(t/den) for t in left)
        le((1-2*alpha)*e-alpha*c,l)
        le(q*e-alpha*c,(1-2*alpha)*e-alpha*c)
        delta=float(alpha)*e
        if len({x*x for x in b})>1:
            need(delta<0)
            return 1,len(halves)
        eq(delta,0)
    return 0,len(halves)

def main():
    v=(-sqrt(2),0,0,sqrt(2))
    h=fsum(phi(x) for x in v)/4
    eq(h,-log(2))
    need(h/3<0)
    print('Four-symbol old comparison, left minus right = -ln(2)/3 < 0.')
    rng=Random(26751)
    n=fail=halves=0
    for m in [4,6,8,10,12]:
        inputs=product((-1,0,1),repeat=m) if m<=6 else (
            [rng.randrange(-9,10) for _ in range(m)] for j in range(30))
        for row in inputs:
            wrong,r=active(row)
            n+=1
            fail+=wrong
            halves+=r
    print('Centered lists',n,'half selections',halves,'strict failures of old comparison',fail)
    print('Exact conditional moments and new total mean square. Numerical entropy comparisons passed.')
    L=Fr(694,1000)
    need(sum(L**n/prod(range(1,n+1)) for n in range(6))>2)
    cost=sum((194+18*k*L)/(2**k-2) for k in range(2,9))+(194+180*L)/255
    need(cost<184)
    print('Additive series rational upper bound',cost)
if __name__=='__main__':
    main()
