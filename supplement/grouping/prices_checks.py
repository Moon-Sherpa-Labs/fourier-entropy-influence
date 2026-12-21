"""Numerical quadrature in time to check individual costs and joint constraints."""
from common28 import *

# Gauss-Legendre nodes on [0,1], mirrored, weights normalized for this interval.
def points(end,step):
    gs=[(.1834346424956498,.3626837833783620),
        (.5255324099163290,.3137066458778873),
        (.7966664774136267,.2223810344533745),
        (.9602898564975363,.1012285362903763)]
    for v in range(round(end/step)):
        for x,y in gs:
            for z in [-1,1]:yield step*(v+(1+z*x)/2),step*y/2

def integrate(n,p,end,step):
    ab=[(s,b) for s in p for b in (1<<i for i in range(n)) if s&b]
    ans=Counter()
    sets=[]
    for y in cube(n):
        row=[(s,float(p[s]),size(y^s)) for s in p if s&~y==0]
        if not row:continue
        bits=[1<<i for i in range(n) if y>>i&1]
        pairs=[(s,j,i) for j,(s,x,d) in enumerate(row) for i in bits if s&i]
        sets.append((n-size(y),row,bits,pairs))
    for t,v in points(end,step):
        q=exp(-t)
        powq=[q**k for k in range(n+1)]
        powr=[(1-q)**k*v for k in range(n+1)]
        for d,row,bits,pairs in sets:
            den=sum(x*powq[k] for s,x,k in row)
            absent={i:sum(x*powq[k] for s,x,k in row if not s&i)/den for i in bits}
            for s,j,i in pairs:ans[s,i]+=powr[d]*powq[row[j][2]]*absent[i]
    need(set(ans)==set(ab))
    return ans

def checks(n,p,c,step=.5,end=48):
    I=sum(x*size(s) for s,x in p.items())
    d=integrate(n,p,end,step)
    D=Counter()
    for (s,i),z in d.items():D[s]+=z
    for s,x in p.items():
        le(D[s],-log(x))
        c['surprises']+=1
    R=H(p.values())-sum(x*D[s] for s,x in p.items())
    le(0,R)
    le(R,I)
    for a in cube(n):
        dual=fsum(x*exp(sum(d[s,i] for i in (1<<j for j in range(n)) if a&i))
                    for s,x in p.items() if not a&~s)
        le(dual,1)
        c['exponential constraints']+=1
    for q in [Fr(1,2),Fr(1,9)]:
        L,U,M=make_bounds(p,n,q)
        Z=fsum(p[s]*min(-log(q),v) for (s,i),v in d.items())
        le(Z,U)
        le(L,Z+I*log1p(e))
        c['truncated costs']+=1
    c['occupied pairs']+=len(d)
    return d

if __name__=='__main__':
    c=Counter()
    err=0.
    for j,(_,w,_) in enumerate(laws()):
        n=len(w).bit_length()-1
        p=square(w)
        d=checks(n,p,c)
        if j%23==0 or n==4:
            e2=integrate(n,p,56,.25)
            err=max([err]+[abs(v-e2[z]) for z,v in d.items()])
            c['finer quadratures']+=1
    print('Finite integration checks',dict(c))
    print('Largest change in individual costs on refinement',format(err,'.2g'))
    for n in (1,2,4,8):
        u=Fr(1,2**(20*n))
        p={0:1-u,(1<<n)-1:u}
        d=checks(n,p,c,.125,64)
        expected=20*log(2)
        for x in d.values():eq(x,expected)
        crossing=log((1-u)/u)/n
        print('Repeated bit dimension, cost, crossing',n,round(max(d.values()),9),round(crossing,9))
