"""Check restricted entropy losses and two small exact matching examples."""
from core import *

def critical():
    lo,hi=1/8,1/4
    need(7**9>8**8 and 3**5<4**4)
    for _ in range(55):
        p=(lo+hi)/2
        if (1+p)*log1p(-p)-p*log(p)>0:lo=p
        else:hi=p
    return (lo+hi)/2

def basic(v):
    n=len(v).bit_length()-1
    M=1<<(n-1)
    w=vec_weight(v)
    scale=dot(v[0],v[0])
    mass=sum(w)
    V=sum(sqrt(vec_dist(v[x],v[y])/scale) for x,y,i in edges(n))/len(v)
    h=sum(binary(sum(t for j,t in enumerate(w) if j&(1<<i))/mass) for i in range(n))
    t=min(critical(),1/M)
    le(H(w),h)
    le(h,V*sqrt(M/t)*binary(t))
    for k in range(n):
        tail=[(j.bit_count(),x) for j,x in enumerate(w) if j.bit_count()>k]
        vol=sum(x for d,x in tail)
        if not vol:continue
        u=sum(d*x for d,x in tail)/vol
        B=n*binary(u/n)
        le(H([x for d,x in tail]),B)
        le(B,u*log(e*n/(k+1)))

def chosen(r,ell):
    # r+1 disjoint pairs of data sites. Only even-parity choices at the address.
    k=r+1
    nx=2*k
    nr=r*ell
    n=nx+nr
    even=[sum(1<<(2*i+((b>>i)&1)) for i in range(k)) for b in cube(k)
          if b.bit_count()%2==0]
    all0=[sum(1<<(2*i+((b>>i)&1)) for i in range(k)) for b in cube(k)]
    def addr(a):
        return sum(1<<i for i in range(r) if ((a>>(i*ell))&((1<<ell)-1)).bit_count()>ell//2)
    f=[(-1)**((x&even[addr(x>>nx)]).bit_count()) for x in cube(n)]
    P=weights(f)
    B=marginal(P,((1<<nr)-1)<<nx)
    need(P[0]==0 and sum(P)==4**n)
    g=[(-1)**(a.bit_count()>ell//2) for a in cube(ell)]
    b0=weights(g)
    b0[0]+=4**ell
    for i,p in enumerate(B):
        a=prod(b0[(i>>(j*ell))&((1<<ell)-1)] for j in range(r))
        need(p*(2*4**ell)**r==a*sum(B))
    Q=[0]*len(P)
    for s,p in enumerate(P):
        j,t=divmod(s,1<<nx)
        need(p*len(even)==(B[j] if t in even else 0))
        if t in all0:Q[s]=B[j]
    # All data masks of size at most r and every full control label jointly.
    count=0
    for mask in cube(nx):
        if mask.bit_count()>r:continue
        left=Counter(pick(s,mask) for s in even)
        right=Counter(pick(s,mask) for s in all0)
        need({i:2*a for i,a in left.items()}==right)
        count+=1
    need(sum(Q)==sum(P)*len(all0) and total(Q)==total(P)*len(all0))
    need(total(P)==influence(f)*(1<<n))
    eq(H(P),r*log(2)+H(B))
    eq(H(Q)-H(P),log(2))
    print('n=%d r=%d ell=%d masks=%d I=%.6f P=%.9f Q=%.9f'%(n,r,ell,count,total(P)/sum(P),H(P),H(Q)))

def separation():
    # Uniform square U. Empirical excesses (2,-1,1,-2)/16 in cyclic order.
    pts=[(0,0),(1,0),(1,1),(0,1)]
    A=[6,3,5,2]
    U=[4]*4
    Q=[5,4,4,3]
    # All halfspace traces are empty, full or cyclic intervals, since the square is convex.
    gap=max(sum(A[(i+j)%4]-4 for j in range(k)) for i in range(4) for k in range(5))
    need(gap==2 and sum(abs(z-4) for z in A)//2==3)
    need(sum(Q)==sum(A)==16)
    for j in range(2):
        v=[p[j] for p in pts]
        need(dot(A,v)==dot(Q,v))
    need(sum(max(0,x-y) for x,y in zip(Q,U))<=gap)
    le((1-gap/16)*log(4*(1-gap/16)),H(Q))
    le(H(A),H(Q))
    print('Square. Halfspace discrepancy 2/16, total variation 3/16, exact matched pair.')

def main():
    rng=Random(234)
    count=0
    for n in range(1,4):
        for f in signs(n):
            basic([(x,) for x in f])
            count+=1
    for n in range(1,7):
        for v in vec_cases(n,rng,32):
            basic(v)
            count+=1
    print('Marginal and tail bounds, nonzero dimensions:',count)
    print('n, singleton marginal ratio and optimal vector relaxation')
    for n in (1,2,3,4,5,10,20):
        m=1<<(n-1)
        t=min(critical(),1/m)
        vals=[m*binary(1/m),sqrt(m/t)*binary(t)]
        le(*vals)
        if n>=4:eq(*vals)
        print(n,'%.9f %.9f'%tuple(vals))
    chosen(2,1)
    chosen(3,1)
    chosen(2,3)
    separation()

if __name__=='__main__':main()
