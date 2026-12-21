"""Ternary signed supports. All nonempty tables through three bits."""
from common import *
from chain_checks import phi

def constants():
    need(5**145*3**27 < 2**380)
    for x,y,t,sgn in [(3,8,955,-1),(1,64,116,1),(1,8,543,1)]:
        # Compare y^y / (x^x (y-x)^(y-x)) to 2^(y*t/1000).
        a=y**(y*1000)
        b=(x**x*(y-x)**(y-x))**1000*2**(y*t)
        need((a-b)*sgn>0)
    K=Q(19,6)
    need(Q(955,1000)+1-Q(116,1000)-2+K/4-(K-2)*Q(543,1000)<0)
    need(Q(457,1000)*(K-2)+Q(884,1000)<Q(21,32)*(K-1))
    need(Q(7,15)+(Q(208,100)-Q(96,100))/2/Q(96,100)**3 < K-2)
    # ln(8)=6 atanh(1/3).
    z=Q(1,3)
    a=6*sum(z**(2*j+1)/(2*j+1) for j in range(5))
    need(Q(196,100)<a<a+6*z**11/(11*(1-z*z))<Q(208,100))
    need(1-(Q(31,32))**2<Q(1,16) and Q(96,100)**2<Q(15,16))

def measures(z):
    N=len(z)
    n=N.bit_length()-1
    k=sum(t*t for t in z)
    b=log2(N/k)
    a=walsh(z)
    weights=[t*t for t in a]
    need(sum(weights)==N*k)
    edges=[]
    for j in range(n):
        count=sum((z[x]-z[x^(1<<j)])**2 for x in range(N) if not (x>>j&1))
        need(2*sum(t for s,t in enumerate(weights) if s>>j&1)==N*count)
        edges.append(count)
    m=sum(edges)/k
    B=H(weights)-b
    D=m-b
    return k,b,m,B,D,a,edges

def test(z):
    k,b,m,B,D,a,edges=measures(z)
    n=len(edges)
    N=len(z)
    A=tuple(map(abs,z))
    _,_,m0,B0,D0,u,_=measures(A)
    graph=tuple(int(t==s) for s in (1,-1) for t in z)
    kg,bg,mg,Bg,Dg,v,eg=measures(graph)
    need(v==u+a and kg==k and eg[-1]==k)
    near(bg,b+1)
    near(2*Bg,B+B0)
    near(2*Dg,D+D0)
    below(D0,D)
    below(0.,B)
    below(0.,D)
    below(B,3*D+eta(D/n)*n/2 if n and D>0 else 0.)
    points=[x for x,t in enumerate(z) if t]
    varying=0
    for x in points:varying|=x^points[0]
    subcube=(k==1<<varying.bit_count()) and abs(sum(z))==k
    need((abs(D)<1.e-10)==subcube)
    if subcube:near(B,0)
    for j,count in enumerate(edges):
        e=count/k
        r,s=slices(z,j)
        p=sum(t*t for t in r)/k
        delta=1-binary(p)
        g=e-delta
        below(0,g)
        if e<=1:below(delta,e*e)
        child=[measures(z0) for z0 in [r,s] if any(z0)]
        DB=B-sum(t[0]*t[3] for t in child)/k
        DD=D-sum(t[0]*t[4] for t in child)/k
        near(DD,g)
        psi=0.
        bit=1<<j
        for t in range(N):
            if t&bit:continue
            x,y=a[t],a[t+bit]
            w=x*x+y*y
            if w:
                psi+=w*(binary(y*y/w)+1-binary((x+y)**2/(2*w)))/(N*k)
        near(DB,psi-2*delta)
        below(DB,phi(e)-2*delta)
        below(phi(e)-2*delta,3*g+.5*eta(g))
        if g>1.e-10 and e>=.75:below(DB,19*g/6)
    return (B/D if not subcube else 0.,D/m if m else 0.,max(edges,default=0)/k,subcube)

if __name__=='__main__':
    constants()
    print('Exact inequalities for TERNARY, including endpoint entropies.')
    count=cases=sub=0
    for n in range(4):
        best=[]
        for z in product([-1,0,1],repeat=1<<n):
            if not any(z):continue
            v=test(z)
            count+=1
            cases+=n
            sub+=v[-1]
            if not best or v[0]>best[0][0]+1.e-10:best=[v]
            elif abs(v[0]-best[0][0])<1.e-10:best.append(v)
        print('n',n,'max B/D %.9f'%best[0][0],'numerical ties',len(best))
        if n==3:
            need(best[0][0]>19/6)
            need(all(v[1]>=.125 and v[2]<.75 for v in best))
    print('Nonempty ternary tables',count,'directions',cases,'constant-sign subcubes',sub)
    rng=Random(39980)
    for j in range(60):
        n=4+j%6
        z=[rng.choice([0,0,0,1,-1] if j%2 else [0,1,-1]) for _ in range(1<<n)]
        z[0]=1
        test(tuple(z))
    print('PASS. Also 60 samples at n=4..9. Walsh and edge identities exact. Logarithms and ratios rounded.')
