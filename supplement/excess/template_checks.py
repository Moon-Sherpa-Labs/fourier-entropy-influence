"""Template arithmetic for PROFILE and RESIDUAL. These are small local cubes."""
from common import *
from ternary_checks import measures

def sign(x):
    return int(x>0)-int(x<0)

def opposite(z,x):
    n=len(z).bit_length()-1
    return sum(z[x]==-z[x^(1<<i)] for i in range(n)) if z[x] else 0

def template(z,j,k,event):
    ell=len(event).bit_length()-1
    n=len(z).bit_length()-1
    r=k+ell+1+j*n
    full=1<<r
    loc=k+ell+1
    def unoriented(x):
        if x&((1<<k)-1):return 0
        out=event[(x>>k)%len(event)]*(1-2*(x>>(loc-1)&1))
        for t in range(j):out*=z[(x>>(loc+t*n))%len(z)]
        return out
    u=tuple(map(unoriented,range(full)))
    Z=tuple(a-b for a,b in zip(u,reversed(u)))
    law=walsh(Z)
    w=walsh(u)
    need(all(a==(2*b if t.bit_count()%2 else 0) for t,(a,b) in enumerate(zip(law,w))))
    p=Q(sum(event),len(event))
    size,b,m,B,D,c,edges=measures(z)
    rho=p*Q(size,len(z))**j/(1<<k)
    need(sum(x*x for x in u)==full*rho and sum(u)==0)
    need(sum(x*x for x in Z)==2*full*rho and sum(Z)==0 and set(Z)<={-1,0,1})
    a=walsh(event)
    for s,v in enumerate(w):
        target=a[(s>>k)%len(event)]*2*(s>>(loc-1)&1)
        for t in range(j):target*=c[(s>>(loc+t*n))%len(z)]
        need(v==target)
    tau=Q(sum(opposite(z,x) for x in range(len(z))),size)
    absD=measures(tuple(map(abs,z)))[4]
    near(float(tau),(D-absD)/2)
    ttotal=0
    for x in range(full):
        T=opposite(Z,x)
        ttotal+=T
        di=[Z[x]-Z[x^(1<<i)] for i in range(r)]
        need(sum(map(sign,di))==sum(di)-T*Z[x])
    need(ttotal==2*full*rho*(1+j*tau))
    _,be,me,Be,De,_,_=measures(event)
    _,bt,mt,Bt,Dt,_,_=measures(u)
    for calc,pred in [(bt,k+be+j*b),(mt,k+me+2+j*m),(Bt,Be+j*B),(Dt,De+2+j*D)]:
        near(calc,pred)
    return Z

def collisions(rng):
    extra=0
    for n in range(1,8):
        N=1<<n
        for s in range(20):
            parts=[tuple(rng.choice([0,0,0,-1,1]) for x in range(N)) for j in range(1+s%6)]
            B=tuple(map(sum,zip(*parts)))
            G=tuple(map(sign,B))
            left=right=0
            for x in range(N):
                for i in range(n):
                    y=x^(1<<i)
                    z=B[x]-B[y]
                    g=G[x]-G[y]
                    v=[sign(p[x]-p[y]) for p in parts]
                    q=sum(map(abs,v))
                    error=q*(q-1)
                    need(abs(g)<=z*g)
                    need(abs(abs(g)-sum(v)*g)<=4*error)
                    need(max(0,abs(sum(v))-1)<=error and max(0,abs(z)-2)<=2*error)
                    left+=abs(g)
                    right+=2*z*G[x]
                    extra+=int(q>=2)
            need(left<=right)
    return extra

def scaling(z,t):
    size,b,m,B,D,c,edges=measures(z)
    a=3/log(2)
    u=a*t
    v=(u+a)/2
    w=3+log(2)*u*B/(2*D)
    kappa=a+u/2*(1+measures(tuple(map(abs,z)))[4]/D)
    need(D>0 and b/D<1/t)
    for d in [32,256,2048]:
        N=(1<<d)+1
        L=log(N)
        M=2*N*(N-1)*(N-2)
        j=int(u*L/D)
        # The product seed has probability 2^-jb. Floor tuned exactly as an integer.
        p=Q(size,len(z))**j*M
        k=p.numerator.bit_length()-p.denominator.bit_length()
        if p<1<<k:k-=1
        need(k>=1 and 1<<k<=p<1<<(k+1))
        ell=int(sqrt(L))+1
        cnt=(1<<(k+ell))//p
        need(1<<(ell-1)<=cnt<=1<<ell)
        lam=p*cnt/(1<<(k+ell))
        need(1-Q(2,1<<ell)<lam<=1)
        below(abs(v-(k+j*m)/(2*L)),(D+3)/L)
        below(abs(w-(k+j*(2*b+B)/2)*log(2)/L),(B+3)/L)
        tau=sum(opposite(z,x) for x in range(len(z)))/size
        below(abs(kappa-(k+j*(m-tau))/L),(m+3)/L)
    print('seed',z,'u/a',t,'target v w kappa %.7f %.7f %.7f'%(v,w,kappa))

if __name__=='__main__':
    rng=Random(8242)
    count=0
    for z in product([-1,0,1],repeat=4):
        if not any(z):continue
        for j in [1,2]:
            template(z,j,2,(1,1,1,0))
            count+=1
    for r in range(24):
        z=(1,)+tuple(rng.choice([-1,0,1]) for _ in range(7))
        template(z,2,2,(1,1,0,r%2))
        count+=1
    print('Direct local templates',count,'exact orientations, coefficients, active counts and divergence.')
    print('140 small signed sums, oriented collision checks',collisions(rng))
    scaling((1,-1),.5)
    scaling((1,0,0,1),.5)
    scaling((1,1,1,0),.25)
    scaling((1,-1,0,0),.25)
    scaling((1,0,0,-1),.25)
    print('PASS. Tuning arithmetic at d=32,256,2048. Rounded log diagnostics.')
    print('No full growing group, convergence in law, asymptotic rate or supremum tested.')
