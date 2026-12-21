"""Residual after equal-pair removal, affine laws and cubic control."""
from geometry import *

def values(a,b):
    w=a*a+b*b
    if not w:
        return 0.,0.
    u=Fr(b*b,w)
    v=Fr((a+b)**2,2*w)
    return w*(eta(u)+eta(1-u)),w*(L-eta(v)-eta(1-v))

def edge_sums(g):
    a=wht(g)
    h=u=0.
    for t in cube(len(a).bit_length()-1):
        M=t
        while M:
            i=M&-M
            M-=i
            x,y=values(a[t],a[t^i])
            h+=x
            u+=y
    return h/len(g)**2,u/len(g)**2

@lru_cache(None)
def J(g):
    n=len(g).bit_length()-1
    if not n:
        return 0.
    return (edge_sums(g)[1]+sum(
        J(tuple(x for k,x in enumerate(g) if k>>j&1==z))/2
        for j in range(n) for z in (0,1)))/n

def residual(g):
    n=len(g).bit_length()-1
    R=H(weights(g))-2*J(g)
    le(0,R)
    le(J(g),2*influence(g)/len(g))
    h,u=edge_sums(g)
    le(u,h)
    return R,h-u

def deleted(f):
    n=len(f).bit_length()-1
    N=len(f)-1
    r=[0.]*(n+1)
    t=[0.]*(n+1)
    for R in subsets(N):
        k=R.bit_count()
        for X in subsets(N^R):
            g=tuple(f[s|X] for s in sorted(subsets(R)))
            a,b=residual(g)
            div=comb(n,k)*(1<<(n-k))
            r[k]+=a/div
            t[k]+=b/div
    for k in range(1,n+1):
        eq(k*(r[k]-r[k-1]),t[k])
    eq(r[n],sum(t[k]/k for k in range(1,n+1)))

def arrays():
    count=0
    for a,b in product(range(-12,13),repeat=2):
        if a==b==0:
            continue
        x=0 if abs(a)>=abs(b) else 7
        v=lambda k:3 if k==0 else -1
        def coef(k):
            return a*v(x)*v(k)+b*v(7^x)*v(7^k)
        p,q=coef(x),coef(x^1)
        need(abs(p)>=2*abs(q)>0)
        need(q*q>=4*max(a*a,b*b))
        h,u=values(p,q)
        le((a*a+b*b)/512,(h-u)/256)
        count+=1
    for sign in (-1,1):
        v=[(3 if k==0 else -1)+sign*(3 if k==7 else -1) for k in cube(3)]
        need(all(v[k]==0 or v[k^j]==0 or abs(v[k])==abs(v[k^j])
                 for k in cube(3) for j in (1,2,4)))
    return count

def triples():
    count=0
    for choices in product(range(4),repeat=4):
        g=[]
        for s in cube(8):
            x=s&7
            y=s>>3&7
            z=choices[s>>6]
            g.append((-1)**((x==0)+(y==0)+(z&1)+(z>>1)*(x^y).bit_count()))
        a=wht(g)
        data=[values(a[i],a[i+1]) for i in range(0,256,2)]
        le(Fr(1,512),fsum(h-u for h,u in data)/len(g)**2)
        count+=1
    return count

def quadratic():
    count=agree=0
    for n in range(5):
        E=[(1<<i)|(1<<j) for i in range(n) for j in range(i)]
        for A in cube(len(E)):
            v=[e for j,e in enumerate(E) if A>>j&1]
            f=tuple((-1)**sum((s&e)==e for e in v) for s in cube(n))
            a,b=residual(f)
            eq(a,0)
            eq(b,0)
            # The image is the set of all sums of columns over F2.
            for R in subsets(len(f)-1):
                C={0}
                for j in range(n):
                    if R>>j&1:
                        row=sum(e^(1<<j) for e in v if e>>j&1)&R
                        C|={x^row for x in C}
                dirs=[1<<j for j in range(n) if (1<<j) in C]
                for X in subsets((len(f)-1)^R):
                    sites=sorted(subsets(R))
                    w=weights([f[X|s] for s in sites])
                    B={s for s,x in zip(sites,w) if x}
                    need(len(set(w)-{0})==1 and {s^min(B) for s in B}==C)
                    need([1<<j for j in range(n) if all((s^(1<<j)) in B for s in B)]==dirs)
                    agree+=1
            count+=1
    return count,agree

if __name__=='__main__':
    num=0
    for n in range(4):
        for f in signs(n):
            deleted(f)
            num+=1
    rng=Random(34)
    for _ in range(12):
        deleted(tuple(rng.choice((-1,1)) for _ in cube(4)))
    print('restriction identity signs through three bits',num,'plus four-bit signs',12)
    print('quadratic graphs and graph restrictions',*quadratic())
    print('coefficient arrays',arrays(),'all two-bit controls for paired triples',triples())
    K=1<<42
    M=1<<100
    need(4*K<M and M%8==0)
    need(3*(Fr(M,2*K*(M-1))+Fr(K,M-1))<Fr(1,2**39))
    need(Fr(1,2)*Fr(1,2**22)*Fr(1,512)*Fr(1,2)*Fr(1,4)==Fr(1,2**35))
    need(Fr(1,2**35)-Fr(1,2**39)>Fr(1,2**36))
    B=4096
    need(Fr(1,4)-Fr(2,B-1)-Fr(B,64*(B-1))-Fr(64,B-1)>Fr(1,5))
    tests=0
    for c in [1,2,3,4,8,16,32]:
        k=2*c+4
        D=1<<(k-1)
        groups=1<<(k-1).bit_length()
        need(1+(D-2)**2>=3**(2*c+1))  # e<3
        for x,y in product(range(-8,9),repeat=2):
            if not x or abs(y)>abs(x):
                continue
            v=(D-1)*x
            z=-y
            a=(D-1)*v-z
            b=-(v+z)
            need(abs(a)>=(D-2)*abs(b) and 2*abs(b)>=D*abs(x))
            need(8*b*b>=(x*x+y*y)*D**2)
            tests+=1
        alpha=Fr(1,(1<<(2*k+4*groups))*32*groups*D**2)
        K=1<<int(4*k/alpha).bit_length()
        M=1<<int(1+4*k*K/alpha).bit_length()
        need(M>groups*K and M%(2*groups)==0)
        need(k*(Fr(M,2*K*(M-1))+Fr(K,M-1))<alpha/2)
    print('cutoff and amplitude tests',tests)
    print('PASS. Exact support, amplitude and scale tests. Entropies numerical. No large graphs built.')
