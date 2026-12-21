"""Exact average over threshold cells, edges, degrees and binomial counts."""
from common29 import *

def general(f,g,a,c):
    N=len(g)
    n=N.bit_length()-1
    fg=wht(g)
    d=max((size(s) for s,v in enumerate(fg) if v),default=0)
    R=[y-a*x for x,y in zip(f,g)]
    E=Fr(sum(v*v for v in R),a*a*N)
    Q=Fr(total(weights(R)),N*N*a*a)
    tail=Fr(sum(size(s)*x for s,x in enumerate(weights(f)) if size(s)>d),N*N)
    need(Q<=d*E+tail)
    edges=[(i,i^b) for i in range(N) for b in (1<<j for j in range(n)) if i&b]
    need(2*N*a*a*Q==sum((R[i]-R[j])**2 for i,j in edges))
    avg=0
    for j in range(-a,a):
        # one cell of width 1/(2a), all jumps are endpoints
        b=[1 if 4*y>=2*j+1 else -1 for y in g]
        avg+=Fr(influence(b),N*2*a)
        for L in [b,[1 if 2*y>=j else -1 for y in g]]:
            need(sum(x!=y for x,y in zip(f,L))<=4*N*E)
            c['threshold cells and endpoints']+=1
    base=Fr(influence(f),N)
    diff=max(0,avg-base)
    need(diff<=8*n*E and diff<=4*a*Q and diff**2<=32*n*E*Q)
    if a==1:
        need(N*influence([1 if y>=0 else -1 for y in g])<=4*total(weights(g)))
    c['general cases']+=1

def direct(c):
    # q=1, d=2, h=1, a=4 as in (2). Complete truth table.
    n=17
    a=4
    N=15
    T=2**n
    f=[par(y&3) for y in range(T)]
    g=[a*x if y&1 else N-2*size(y>>2) for y,x in enumerate(f)]
    need(0 not in g)
    w=wht(g)
    need(w[3]==a*T//2 and max(size(s) for s,x in enumerate(w) if x)==2)
    need(2*sum((y-a*x)**2 for y,x in zip(g,f))==(2*a*a-1)*T)
    need(2*sum(y*x for y,x in zip(g,f))==a*T)
    need(2*sum(y*y for y in g)==(2*a*a-1)*T)
    for j in range(-2*a,2*a+1):
        # t=j/(2*a). Includes all ties and gaps in the central region.
        b=[1 if 2*z>=j else -1 for z in g]
        corr=Fr(sum(x*y for x,y in zip(f,b)),T)
        if j==-2*a:
            need(corr==0)
            continue
        need(corr==Fr(1,2))
        ell=ceil(Fr(j-2,4))
        need(j-2<=4*ell<j+2)
        count=0
        vmax=0
        for i,x in enumerate(b):
            z=sum(x!=b[i^(1<<k)] for k in range(2,n))
            vmax=max(vmax,z)
            count+=z
        need(vmax>=8 and Fr(count,T)==Fr(15*comb(14,7+ell),2*4**7))
        c['17-bit selector checks']+=1

def ratios(c):
    for a in range(4,202,2):
        m=(a*a-2)//2
        C=comb(2*m,m)
        need(C**2*4*m>=16**m)
        z=C
        for l in range(a//2+1):
            need(l*l<=m-l+1)
            need(3*z>C)
            if a<=40:need(z==comb(2*m,m+l))
            z=z*(m-l)//(m+l+1)
            c['binomial ratios']+=1
    print('q, d, log2(a), log2 squared error upper, log2 influence ratio lower')
    for q in (1,4,8,16,32,64,128):
        print(q,8*q,2*q,1-q,format(q+log2(7/(32*e)),'.6f'))

if __name__=='__main__':
    c=Counter()
    rng=Random(29014)
    for n in range(4):
        for f in signs(n):
            for a in (1,2,7):
                g=[rng.randrange(-a-1,a+2) for x in f]
                general(f,g,a,c)
    direct(c)
    ratios(c)
    print('Threshold influence controls',dict(c))
