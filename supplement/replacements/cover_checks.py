"""Exact cover and triangular corrections. At most four binary sites."""
from common29 import *

@lru_cache(None)
def downward(mask):
    if not mask:return (frozenset(),frozenset([0]))
    i=mask&-mask
    D=downward(mask^i)
    return tuple(a|frozenset(t|i for t in b) for a in D for b in D if b<=a)

@lru_cache(None)
def charts(n):
    L=[]
    for A in cube(n):
        for D in downward((2**n-1)^A):
            if not D:continue
            B=tuple(sorted(A|t for t in D))
            w=sum(Fr(1,4**size(t)) for t in D)
            L.append((B,w,A))
    return L

def dual(v,n,c):
    for B,w,a in charts(n):
        need(sum(v[i] for i in B)<=w,n,B,v,w)
        c['dual constraints']+=1

def round_table(f,d,a,L,c):
    N=len(f)
    U={}
    w=0
    for B,_,A in L:
        for t in B:
            if size(t)<=d:
                U[t]=A
                w+=Fr(1,4**size(t^A))
    g=[0]*N
    p=wht(f)
    for t in sorted(U,key=lambda t:(size(t),t),reverse=True):
        A=U[t]
        b=t^A
        corr=a*p[t]-wht(g)[t]
        z=round(Fr(2**size(b)*corr,N))
        for x in range(N):
            if x&b==0:g[x]+=z*par(x&A)
        if z:c['nonzero adjustments']+=1
    out=wht(g)
    for s,h in enumerate(out):
        if s not in U:need(h==0)
        else:
            need(size(s)<=d and abs(a*p[s]-h)*2*2**size(s^U[s])<=N)
    E=Fr(sum((a*x-y)**2 for x,y in zip(f,g)),a*a*N)
    rem=Fr(sum(x*x for s,x in enumerate(p) if s not in U),N*N)
    need(E<=rem+w/(4*a*a))
    c['tables rounded']+=1

def costs(c):
    # One-bit optima, tensor dual feasibility, point sign and path obstruction
    D=[(Fr(1),Fr(1,4)),(Fr(5,8),Fr(5,8)),(Fr(1,4),Fr(1))]
    for u in (Fr(j,40) for j in range(41)):
        if u<=Fr(1,5):r=(1-u,4*u)
        elif u>=Fr(4,5):r=(4*(1-u),u)
        else:r=(Fr(4,5),)*2
        v=tuple(x/y if y else 0 for x,y in zip((1-u,u),r))
        dual(v,1,c)
        eq(sum(-p*log(z) for p,z in zip((1-u,u),r) if p),
           min(log(5/4),hb(u)-min(u,1-u)*log(4)) if min(u,1-u)<=.2 else log(5/4))
        c['one-site optima']+=1
    for n in range(1,5):
        for vv in product(D,repeat=n):
            v=[prod(pair[s>>i&1] for i,pair in enumerate(vv)) for s in cube(n)]
            dual(v,n,c)
            c['product witnesses']+=1
    for n in range(3,5):
        b=Fr(5,4)**n
        v=[1]+[(b-1)/(2**n-1)]*(2**n-1)
        dual(v,n,c)
        p=Fr(1,2**n)
        nu=4*p*(1-p)
        q=[1-nu]+[nu/(b-1)]*(2**n-1)
        f=[-1]+[1]*(2**n-1)
        P=weights(f)
        need(q[0]>=q[1])
        need(all(x*y==Fr(z,4**n) for x,y,z in zip(q,v,P)))
        eq(H(P)+nu*log(v[1]),hb(nu)+nu*log(b-1))
        c['point witnesses']+=1
    f=[((par(t&1)+par(t&2))*par(t&4)+(par(t&1)-par(t&2))*par(t&8))//2 for t in cube(4)]
    need(set(f)=={-1,1} and set(polar(weights(f)))=={5,6,9,10})
    dual([Fr(1,2) if t in (5,6,9,10) else 0 for t in cube(4)],4,c)
    v=(1,Fr(1,4),0,Fr(3,10))
    dual(v,2,c)
    need(sum(v)>Fr(3,2))
    dual([v[t%4]*v[t//4] for t in cube(4)],4,c)
    # Exhaust all nonempty cost targets on <=3 sites using exact subset DP
    for n in (1,2,3):
        A=[(sum(1<<t for t in B),w) for B,w,_ in charts(n)]
        cost=[0]
        for g in range(1,2**(2**n)):
            val=min(w+cost[g&~b] for b,w in A if b&g)
            cost.append(val)
            need(1<=val<=size(g))
            if n==2 and g==11:
                need(val==Fr(25,16),val)
                print('path mesh',Fr(3,2),'dual sum',sum(v),'exact integral cover',val)
            c['target families']+=1

if __name__=='__main__':
    c=Counter()
    costs(c)
    rng=Random(29023)
    for n in (1,2,3,4):
        cases=signs(n) if n<=3 else (tuple(rng.randrange(-5,6) for _ in cube(n)) for j in range(32))
        for f in cases:
            for d in range(n+1):
                L=[rng.choice(charts(n)) for _ in range(6)]
                for a in (1,5,21):round_table(f,d,a,L,c)
    print('Members by dimension',tuple(len(charts(i)) for i in range(5)))
    print('Cover and rounding checks',dict(c))
