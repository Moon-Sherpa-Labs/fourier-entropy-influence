"""Separate checks of the selector law, branch signs and two small-set measurements."""
from common28 import *

def bv(f):
    return [Fr(sum(f[x]!=f[x^(1<<i)] for x in range(len(f))),len(f)) for i in range(len(f).bit_length()-1)]

def tv(p,q):
    return sum(abs(p.get(b,0)-q.get(b,0)) for b in set(p)|set(q))/2

def marginal(w,A):
    h=Counter()
    for s,p in w.items():h[s&A]+=p
    return h

def piv(f):
    n=len(f).bit_length()-1
    return [sum(1<<i for i in range(n) if f[x]!=f[x^(1<<i)]) for x in cube(n)]

def empirical(seq,A):
    z=Counter(v&A for v in seq)
    return {s:Fr(x,len(seq)) for s,x in z.items()}

def select(c,K):
    s=len(c).bit_length()-1
    flip=bv(c)
    tau=max(flip)
    need(sum(c)==0)
    cnt=0
    for A in cube(s):
        if size(A)>K:continue
        for z in [-1,1]:
            x=[t for t in cube(s) if c[t]==z]
            d=tv(empirical(x,A),{t:Fr(1,2**size(A)) for t in subsets(A)})
            need(d<=sum(q for i,q in enumerate(flip) if A>>i&1)/2)
            cnt+=1
    return cnt,tau

def balanced(s):
    # Choose the nearest number of groups by comparisons of (1-v)^a to 1/2.
    l=1
    while 2*(l+1)*(1<<(l+1))<=s:l+=1
    a=1
    b=Fr((1<<l)-1,1<<l)
    while b**(2*a+1)>Fr(1,4):a+=1
    need(a*l<=s)
    c=[1 if any((x>>(j*l))%2**l==0 for j in range(a)) else -1 for x in cube(s)]
    r=sum(c)//2
    correction=1 if r>0 else -1
    edits=0
    for i,z in enumerate(c):
        if edits==abs(r):break
        if z==correction:c[i]=-z;edits+=1
    need(not sum(c) and Fr(edits,len(c))<=1-b and max(bv(c))<=4*(1-b))
    return c

def small(n,r,cnt):
    s=3
    rng=Random(6008+r+n)
    U=(1<<(s*r))-1
    need(size(U)<n)
    keys=[sum(int(size((x>>(s*j))&7)>=2)<<j for j in range(r)) for x in cube(n)]
    tau=Fr(1,2)
    need(all(keys.count(z)*(1<<r)==1<<n for z in cube(r)))
    base={}
    boundary={}
    parts={}
    kset={}
    for key in cube(r):
        i=rng.randrange(r*s,n)
        rest=[j for j in range(n) if j!=i]
        rng.shuffle(rest)
        pairs=[(1<<p)+(1<<q) for p,q in zip(rest[::2],rest[1::2])]
        parts[key]=pairs
        f=[par(x&(1<<i))*(-1)**sum(x&A==A for A in pairs) for x in cube(n)]
        base[key]=f
        boundary[key]=piv(f)
        kset[key]=[x for x in cube(n) if keys[x]==key]
    g=[base[key][x] for x,key in enumerate(keys)]
    d=piv(g)
    frozen=[boundary[z][x] for x,z in enumerate(keys)]
    w=square(weights(g))
    h=H(weights(g))
    h0=H(weights(base[0]))
    le(abs(h-h0),4*size(U)*log(2))
    for x in range(1<<size(U)):
        need(sum(g[x::1<<size(U)])==0)
        cnt['frozen assignments']+=1
    for A in cube(n):
        if size(A)>2:continue
        mix=Counter()
        bad={z:any(size(A&B)>1 for B in part) for z,part in parts.items()}
        key_bad=Fr(sum(bad.values()),1<<r)
        fmu=empirical(frozen,A)
        nmu=empirical(d,A)
        smu=marginal(w,A)
        for k in cube(r):
            for u,p in empirical(boundary[k],A).items():mix[u]+=p/(1<<r)
        need(tv(mix,fmu)<=tau*size(A))
        need(tv(fmu,nmu)<=tau*size(A))
        # Direct small restrictions and comparison at every full input.
        alt=Counter()
        change=miss=loss=0
        steps=(1<<size(A))
        sub=sorted(subsets(A))
        for x,key in enumerate(keys):
            u=0
            co=0
            for z in sub:
                y=(x&~A)|z
                change+=keys[y]!=key
                u+=base[key][y]!=g[y]
                co+=g[y]*par(frozen[x]&z)
            loss+=u
            v=steps**2-co**2
            miss+=v
            if not bad[key]:need(v==4*u*(steps-u))
            if x&A:continue
            for t in sub:
                alt[t]+=Fr(sum(g[x|z]*par(t&z) for z in sub)**2,(1<<n)*steps)
        need(alt==smu)
        need(loss<=change and Fr(change,(1<<n)*steps)<=size(A)*tau/2)
        need(tv(fmu,smu)<=Fr(miss,(1<<n)*steps**2)<=key_bad+2*size(A)*tau)
        cnt['sets']+=1
        cnt['base words']+=1<<n
        cnt['positive frozen discrepancies']+=int(fmu!=smu)
    cnt['examples']+=1

def scale():
    print('log2 N, selector fraction, K tau, template collision bound, concentration log2 ratio')
    for h in (28,44,72,126):
        N=1<<h
        K=int(sqrt(N)/(h*log(2)))
        s=ceil(sqrt(N*h*log(2)))
        r=4*K+6*h
        l=1
        while 2*(l+1)*(1<<(l+1))<=s:l+=1
        need(2*l*(1<<l)<=s)
        need(r-2*K-2*h>=4*h)
        print(h,round(r*s/N,7),round(4*K/2**l,6),round(2*comb(K,2)/(N-1),7),r-2*K-2*h)

if __name__=='__main__':
    z=0
    for s in range(4,13):
        c=balanced(s)
        v,t=select(c,2)
        z+=v
    print('Conditional subset checks',z)
    d=Counter()
    for n,r in [(5,1),(6,1),(7,2),(8,2),(9,1),(10,2)]:small(n,r,d)
    print('Explicit selector and template tables',dict(d))
    scale()
