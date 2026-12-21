"""Direct Boolean calculations with all data-control partitions on tiny cubes."""
from core import *
from transfer_checks import psi

def run(f,k):
    T=len(f)
    Y=1<<k
    X=T//Y
    n=X.bit_length()-1
    F=wht(f)
    p=[t*t for t in F]
    A=[sum(p[j::Y]) for j in range(Y)]
    S=[sum(p[j*Y:(j+1)*Y]) for j in range(X)]
    U=total(S)/T**2
    V=sum(S[1:])/T**2
    need(total(S)+total(A)==T*influence(f))
    need(T*sum(f[j]!=f[j^(Y<<i)] for j in range(T) for i in range(n))==total(S))
    h=[wht(f[j::Y]) for j in range(Y)]
    Vnum=0
    Z=0
    powers=0.
    flags=0.
    for a in h:
        b=X*X-a[0]**2
        need(sum(t*t for t in a[1:])==b)
        Vnum+=b
        flags+=eta(b/(2*X*X))/Y
        for i,u in enumerate(a):
            if i and u:
                d=i.bit_count()
                u=(u/X)**2
                Z+=u*max(0,-log(u)-d*min(2*log(d),log(n/d)))/Y
                powers+=sqrt(d)*u**(1-1/(4*d))/Y
    need(Vnum*Y==sum(S[1:]))
    le(Z,20*U)
    le(flags,1.5*L*U)
    if not U:
        need(S[0]==T*T)
        return [0.]*8
    # Two-copy check including all possible zero rows.
    both=[0]*Y
    extra=0
    for x in range(X):
        for z in range(x):
            B=[(f[x*Y+j]-f[z*Y+j])//2 for j in range(Y)]
            c=sum(t*t for t in B)
            if not c: continue
            extra+=c*max(0,log(2*c/Y/V))*2/(Y*X*X)
            for j,t in enumerate(weights(B)):
                both[j]+=4*t
    need(both==[a-b for a,b in zip(A,p)])
    le(extra,flags+V/(2*e))
    act=fsum(sum(p[j+Y::Y])*max(0,log(1/V)-2*j.bit_count()) for j in range(Y))/T**2
    err=0.
    data=0.
    counts=single=width=drift=0.
    loss=[0.,0.]
    JJ=[0.,0.]
    for i,c in enumerate(S):
        if not c:continue
        d=i.bit_count()
        m=c/T**2
        u=[v[i] for v in h]
        need(wht(u)==F[i*Y:(i+1)*Y])
        g1=2*d*log(d) if i else 0
        g2=d*log(n/d) if i else 0
        if i:
            data+=m*max(0,log(V/m)-g2)
            z0=defaultdict(list)
            for t in u:
                if t: z0[floor(-2*log(abs(t)/X))].append((t/X)**2/Y)
            bins={j:fsum(v) for j,v in z0.items()}
            eq(fsum(bins.values()),m)
            width+=fsum(sqrt(t) for j,t in bins.items() if j<=g1)**2
            l1=fsum(abs(t)/X for t in u)/Y
            if d==1:
                l2=sum(f[j]!=f[j^(i*Y)] for j in range(T))/T
                le(l1,l2)
        for j in range(Y):
            y=p[i*Y+j]
            if not y:continue
            t=log(A[j]/y)
            z=y/T**2
            s=j.bit_count()
            if i:
                err+=z*max(0,t+log(m))
                if d==1: single+=z*max(0,t-2*s)
            else:
                err+=z*t
            counts+=z*max(0,t-g2-2*s)
            for tag,q in enumerate((2*s,k*psi(s/k) if k else 0.)):
                loss[tag]+=z*max(0,t-min(g1,g2)-q)
                if i:
                    JJ[tag]+=z*q
        if d==1:
            drift+=fsum(p[i*Y+j]/T**2*max(0,-log(m)-2*j.bit_count()) for j in range(Y))
    le(data,(1+L)*U+V/e)
    le(err,V*(1+1/e))
    le(counts,data+act+err)
    le(single,drift+err)
    le(width,fsum((1+2*i.bit_count()*log(i.bit_count()))*x/T**2
                  for i,x in enumerate(S) if i))
    for tag,y in enumerate(loss):
        R=max(2,(JJ[tag]/V)**(1/3))
        le(y,Z+err+[L,4][tag]*R*V+JJ[tag]/(3*(R**2-1)))
        le(y,31*U+5*V**(2/3)*JJ[tag]**(1/3))
    for i in range(n):
        v=sum(v for j,v in enumerate(S) if j>>i&1)/T**2
        if not v:continue
        deriv=[(f[x]-f[x|(Y<<i)])//2 for x in range(T) if not x&(Y<<i)]
        num=sum(t*t for t in deriv)
        need(2*num==round(T*v))
        a0=weights(deriv)
        need([4*a for a in a0]==[v for j,v in enumerate(p) if j&(Y<<i)])
        got=fsum(w*max(0,-log(v)-2*j.bit_count()) for j,w in enumerate(a0))/(T/2)**2
        eq(got,fsum(w*max(0,-log(v)-2*(j.bit_count()-1))
                   for j,w in enumerate(p) if j&(Y<<i))/T**2)
    return [a/U for a in (act,data,counts,single,*loss,width,powers)]

def batch(items):
    q=[run(f,k) for f,k in items]
    print('splits',len(q),'max ratios',*['%.6g'%a for a in map(max,zip(*q))])

if __name__=='__main__':
    print('relative to I_x, activation, within count, conditional count, singleton, combined linear, curve, width, moment')
    for N in (1,2,3):
        def tables():
            for f in signs(N):
                for t in range((1<<N)-1):
                    k=t.bit_count()
                    g=[None]*len(f)
                    for i,w in enumerate(f):
                        g[pick(i,t)|(pick(i,(len(f)-1)^t)<<k)]=w
                    yield g,k
        batch(tables())
    rng=Random(62)
    batch(([rng.choice((-1,1)) for z in cube(n+k)],k)
          for n in (1,2,3,4,5) for k in (1,2,4,6) for _ in range(4))
    batch(([1-2*int((x&1) and y==0) for x in cube(1) for y in cube(k)],k)
          for k in range(1,11))
    print('PASS. Exact raw transforms, derivative and two-copy identities. Ratio tests numerical only.')
