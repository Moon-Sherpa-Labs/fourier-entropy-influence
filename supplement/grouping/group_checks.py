"""All group maps in the stated ranges. Retain cancellations for sign realizations."""
from common28 import *

def project(j,s):
    b=0
    for i,x in enumerate(j):
        if s>>i&1:b^=1<<x
    return b

def single(w,f,M,c):
    p=square(w)
    n=len(w).bit_length()-1
    I=Fr(total(w),sum(w))
    N=M**n
    if f is not None:cfs=wht(f)
    rho=Fr(1)-Fr(2,M)
    mean=M*sum(x*(1-rho**size(s))/2 for s,x in p.items())
    exp2=Fr(0)
    if M>1:
        # Probability both group bits are odd, by multiplying parity indicators.
        exp2=M*(M-1)*sum(x*(1-2*rho**size(s)+(1-Fr(4,M))**size(s))/4 for s,x in p.items())
    K=Kx=D0=0.
    J=Counter()
    mom=Fr(0)
    second=Fr(0)
    union=Counter()
    for j in product(range(M),repeat=n):
        b=defaultdict(list)
        for s in p:b[project(j,s)].append(s)
        y={u:sum(p[s] for s in cells) for u,cells in b.items()}
        h=H(y.values())
        K+=h/N
        mom+=sum(size(t)*z for t,z in y.items())/N
        second+=sum(size(t)**2*z for t,z in y.items())/N
        for t,items in b.items():
            for s in items:
                for v in items:
                    mass=p[s]*p[v]/y[t]/N
                    J[s,v]+=mass
                    union[s,v]+=1
                    D0+=mass*log(p[v]/y[t])
        if f is not None and M<=3:
            vals=Counter()
            hx=0.
            base=[sum(((r>>u)&1)<<i for i,u in enumerate(j)) for r in cube(M)]
            for x in cube(n):
                g=[f[x^r] for r in base]
                ww=wht(g)
                for t,z in enumerate(ww):
                    # Compare amplitude to grouped, signed sum.
                    Z=sum(cfs[s]*par(s&x) for s in b.get(t,[]))
                    need((Z<<M)==z<<n)
                    if b.get(t) and not z:c['cancelled labels']+=1
                    vals[t]+=z*z
                hx+=H([z*z for z in ww])/len(f)
                c['signed restrictions']+=1
            need(all(Fr(vals[t],sum(vals.values()))==y.get(t,0) for t in cube(M)))
            le(hx,h)
            le(h,hx+2*I)
            Kx+=hx/N
        c['maps']+=1
    need(mom==mean and second==mean+exp2 and mean<=I)
    eq(D0,K-H(w))
    need(all(sum(z for (s,v),z in J.items() if s==a)==x for a,x in p.items()))
    need(all(J[s,v]==J[v,s] for s,v in J))
    mi=cond=lower=Adiff=0.
    A=Counter()
    J2=Counter()
    for (s,v),x in J.items():
        k=size(s^v)//2
        need(size(s^v)==2*k)
        r=prod(range(1,2*k,2))
        need(union[s,v]*M**k<=r*N)
        if k:le(log(r),k*log(2*k)-k+1)
        mi+=x*log(x/(p[s]*p[v]))
        cond+=x*log(N/union[s,v])
        lower+=x*log(M**k/r)
        A[s&v]+=x
        J2[s,s&v]+=x
        Adiff+=x*k
        c['pair states']+=1
    le(lower,cond)
    le(cond,K-mi)
    I0=fsum(x*log(x/(p[s]*A[a])) for (s,a),x in J2.items())
    if I:
        le(I0,mi+I*hb(min(1,Adiff/I)))
    if 0<I<=M:
        t=log(M/I)
        L,U,_=make_bounds(p,n,I/M,rounds=32)
        val=I0+t*Adiff
        le(L,val)
        le(K,U+I)
        extra=fsum(x*size(s)*max(0,log(size(s)/I)) for s,x in p.items() if s)
        bound=K+I*log1p(2/e)+extra+min(1,I)
        le(val,bound)
        le(L,bound)
        c['two sided']+=1
    # Directly compute mean map information conditional on S,S'.
    # For every fixed map the two independent posteriors determine T.
    if n<=3:
        gap=0.
        for j in product(range(M),repeat=n):
            y=Counter()
            for s,x in p.items():y[project(j,s)]+=x
            for (s,v),z in J.items():
                a=project(j,s)
                if a!=project(j,v):continue
                x=p[s]*p[v]/(N*y[a])
                gap+=x*log(x*N/z)
        eq(K,mi+gap)
        c['conditional identities']+=1
    if f is not None and M<=3:le(K-Kx,2*I)
    c['cases']+=1

if __name__=='__main__':
    c=Counter()
    for _,w,f in laws():
        for M in range(1,4 if len(w)<=8 else 3):
            single(w,f,M,c)
    print('Grouped parity checks',dict(c))
    # First case deterministic parity, second a fair bit at the same load.
    for w in ([1,0,0,1],[1,1,1,1]):
        need(Fr(total(w),sum(w))==1)
        t=[sum(x for s,x in enumerate(w) if size(s)%2==j) for j in [0,1]]
        print('One group',w,'parity entropy, untruncated bound',round(H(t),8),hb(1.))
    pairs=0
    # Direct even count by a recursion on occupied parity counts.
    for M in (1,2,5,11,20):
        p={0:1}
        for k in range(1,101):
            for _ in range(2):
                z=Counter()
                for i,x in p.items():
                    if i<M:z[i+1]+=(M-i)*x
                    if i:z[i-1]+=i*x
                p=z
            r=prod(range(1,2*k,2))
            need(sum(p.values())==M**(2*k) and p[0]<=r*M**k)
            le(log(r),k*log(2*k)-k+1)
            pairs+=1
    print('Even-count recursions',pairs)
