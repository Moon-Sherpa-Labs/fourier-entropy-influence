"""Tests of the masked Fourier lift with exact integer and rational arithmetic."""
from fractions import Fraction as F
from math import comb
from hidden import need

def walsh(a):
    a=list(a)
    h=1
    while h<len(a):
        for i in range(0,len(a),2*h):
            for u in range(i,i+h):
                a[u],a[u+h]=a[u]+a[u+h],a[u]-a[u+h]
        h*=2
    return a

def restrict(A,j,s):
    b=1<<j
    return [v+s*A[t+b] for t,v in enumerate(A) if not t&b]

def uniform(A,q):
    N=len(A)
    need(sum(t*t for t in A) in (N*N,4*N*N),'squared norm')
    c=walsh(x*x for x in A)
    need(all(c[v]==0 for v in range(1,N) if v.bit_count()<=q),'small marginal')

def Ppair(a,b,kind):
    a,b=abs(a),abs(b)
    if kind=='flat':
        # For tests on flat spectra the normalization gives P(1,1)=2.
        return 2*a*b
    if kind=='sym':
        return min(a,b)*abs(a-b)
    if kind=='orient':
        return min(a,b)*(a-b)
    raise ValueError(kind)

def edge(A,i,kind):
    b=1<<i
    return F(sum(Ppair(x,A[t+b],kind) for t,x in enumerate(A) if not t&b),sum(x*x for x in A))

def cross(A,i,j,kind):
    return edge(A,i,kind)-sum(edge(restrict(A,j,s),i-(i>j),kind) for s in (-1,1))/2

def data_lift(g,blocks,q):
    # Each list within blocks specifies the even chunk sizes. [] is the singleton.
    raw=walsh(g)
    D=sum(map(sum,blocks))
    n=D+len(blocks)
    tags=[]  # (block index, local coordinate, chunk index)
    for h,sizes in enumerate(blocks):
        tags.append((h,0,-1))
        for a,d in enumerate(sizes):
            need(d%2==0 and d>q,'chunks')
            tags.extend((h,1,a) for _ in range(d))
    A=[]
    for v in range(1<<n):
        pos=0
        S=0
        phase=0
        for h,sizes in enumerate(blocks):
            lead=(v>>pos)&1
            count=lead
            pos+=1
            for d in sizes:
                u=(v>>pos)&((1<<d)-1)
                count+=u.bit_count()
                if lead:
                    u^=(1<<d)-1
                phase+=comb(u.bit_count(),2)
                pos+=d
            S|=(count%2)<<h
        A.append((1<<(D//2))*raw[S]*(-1)**phase)
    # A is the unnormalized transform on n bits.
    N=1<<n
    need(all(abs(z)==N for z in walsh(A)),'genuine sign')
    uniform(A,q)
    for j in range(n):
        for sig in (-1,1):
            a=restrict(A,j,sig)
            uniform(a,q)
            need(all(abs(z)==N for z in walsh(a)),'restricted sign')
    for i,(h,b,chunk) in enumerate(tags):
        need(edge(A,i,'sym')==edge(raw,h,'sym'),'original pair')
        for j,(hh,c,cc) in enumerate(tags):
            if i==j:
                continue
            if h!=hh:
                need(cross(A,i,j,'sym')==cross(raw,h,hh,'sym'),'different blocks')
                if not blocks[h]:
                    need(cross(A,i,j,'orient')==cross(raw,h,hh,'orient'),'singleton orientation')
            elif b and c and chunk!=cc:
                for sig in (-1,1):
                    need(edge(restrict(A,j,sig),i-(i>j),'sym')==0,'equal pair')
    print('PASS. Lift',blocks,'n',n,'marginal order',q,flush=True)
    return A

def check_translation(A,index):
    # Translation by one frequency changes only that coordinate's orientation.
    n=len(A).bit_length()-1
    C=[A[t^(1<<index)] for t in range(len(A))]
    for i in range(n):
        for j in range(n):
            if i!=j:
                need(cross(C,i,j,'orient')==(-1)**(index==i)*cross(A,i,j,'orient'),'orientation under translation')

def guarded(A,r):
    n=len(A).bit_length()-1
    N=len(A)
    M=1<<r
    orig=[t//N for t in walsh(A)]
    dilute=[(1-2*((z>>n)&1))*orig[z%N] if z>>(n+1)==M-1 else 1 for z in range(2*M*N)]
    a=walsh(dilute)
    for i in range(n):
        for j in range(n):
            if i!=j:
                need(cross(a,i,j,'sym')*M==cross(A,i,j,'sym'),'diluted defect')
    need(all(sum(u*u for v,u in enumerate(a) if v>>i&1)*M<=len(a)**2
             for i in range(n+r+1)),'low coordinate influences')
    print('PASS. Guarded n',n,'controls',r,'maximum influence at most',F(1,M))

def flat_cases():
    for n in range(2,11):
        g=[(-1)**comb(v.bit_count(),2) for v in range(1<<n)]
        A=walsh(g)
        uniform(A,n-2)
        dH=(n-1)*(n-(n%2))
        for j in range(n):
            a=restrict(A,j,1)
            uniform(a,n-2)
            support=sum(t!=0 for t in a)
            need(support==1<<(n-1-((n-1)%2)),'support')
            dH-=support.bit_length()-1
        need(dH==(n if not n%2 else 1-n),'entropy defect')
        val=sum(cross(A,i,j,'flat') for i in range(n) for j in range(n) if i!=j)
        need(val==(-1)**n*n*(n-1),'flat defect')
    print("PASS. Quadratic entropy and pair formulas through ten bits.")

def main():
    flat_cases()
    # A two-bit raw sign with a flat spectrum.
    g=[1,1,1,-1]
    A=data_lift(g,[[2,2],[2]],1)
    # A singleton whose branch is absent for j=0 and always present for j=1.
    g=[1 if not v&2 else (-1)**((v&1)+(v>>2==0)) for v in range(16)]
    B=data_lift(g,[[],[2],[2],[2]],1)
    need(cross(B,0,1,'orient')==F(1,8),'nonzero orientation')
    check_translation(B,0)
    check_translation(B,3)
    g=[1 if not v&1 else (-1)**(v>>1==0) for v in range(8)]
    C=data_lift(g,[[2,2],[2],[2]],1)
    need(edge(C,0,'sym')==F(1,8),'nonflat')
    need(cross(C,1,3,'sym')==F(1,8),'nonzero within-block pair')
    guarded(C,2)
    gd=[g[(v&1)^((v>>1)&1)^((v>>2)<<1)] for v in range(16)]
    J=data_lift(gd,[[2],[2],[2],[2]],1)
    need(cross(J,0,3,'sym')==-F(1,8),'negative duplication')
    data_lift([1,-1,1,1],[[4],[4]],2)
    print('PASS. Symmetric, asymmetric, duplicate and higher-order checks.')

if __name__=='__main__':
    main()
