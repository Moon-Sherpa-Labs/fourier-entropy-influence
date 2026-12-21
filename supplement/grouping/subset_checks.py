"""Rational reports, dual feasibility, sequential coding and dependence."""
from common28 import *

def run(p,n,t,perm,c):
    # Compute each history explicitly and keep a deterministic cheap report.
    B={s:0 for s in p}
    after=Counter()
    I=sum(x*size(s) for s,x in p.items())
    fee=0.
    mask=0
    # Entropies and conditional information via projected joint outcomes.
    for i in perm:
        b=1<<i
        m=Counter()
        hit=Counter()
        for s,x in p.items():
            m[s&mask]+=x
            if b&s:hit[s&mask]+=x
        prev=B.copy()
        new=((1<<n)-1)^(mask|b)
        for s,x in p.items():
            if not s&b:continue
            price=log(m[s&mask]/hit[s&mask])
            fee+=x*min(t,price)
            if price<=t:B[s]|=b
        def ci(first,second,cond):
            def v(*ops):
                table=Counter()
                for s,x in p.items():table[tuple(f(s) for f in ops)]+=x
                return H(table.values())
            return v(first,cond)+v(second,cond)-v(first,second,cond)-v(cond)
        a0=lambda s:s&mask
        fv=lambda s:s&new
        si=lambda s:s&b
        pp=lambda s:prev[s]
        pt=lambda s:B[s]
        bi=lambda s:B[s]&b
        old=ci(a0,lambda s:s&(new|b),pp)
        cur=ci(lambda s:s&(mask|b),fv,pt)
        term=ci(si,fv,a0)
        rhs=ci(bi,fv,pp)+ci(a0,si,lambda s:(s&new,prev[s]))
        eq(old-cur+term,rhs)
        le(ci(bi,a0,pp),rhs+sum(x for s,x in p.items() if s&b)*log(2))
        c['telescoping identities']+=1
        mask|=b
    for s,x in p.items():after[B[s]]+=x
    objective=H(after.values())+t*sum(x*size(s^B[s]) for s,x in p.items())
    H0,D=fbits(p,n)
    le(fee,objective)
    le(objective,fee+(1+log(2))*I+D)
    le(H0,fee+I+n*exp(-t)/e)
    c['orders']+=1
    return fee

def all_laws():
    c=Counter()
    worst=0
    for kind,w,f in laws():
        n=len(w).bit_length()-1
        p=square(w)
        I=total(w)/sum(w)
        for a in (Fr(1),Fr(1,2),Fr(1,4),Fr(1,9)):
            t=-log(a)
            L,U,M=make_bounds(p,n,a)
            le(L,U)
            worst=max(worst,U-L)
            c['bounds']+=1
            c['exact dual equality']+=int(M==1)
            if a<=Fr(1,4) and I and f is not None:
                top=max(p,key=size)
                need(p[top]>=Fr(4,4**size(top))>a**size(top))
                c['strict']+=1
            orders=permutations(range(n)) if n<4 and a==Fr(1,4) else [tuple(range(n))]
            for perm in orders:
                fee=run(p,n,t,perm,c)
                le(fee,U)
                le(L,fee+(1+log(2))*I+fbits(p,n)[1])
    print('Reports and sequential comparisons',dict(c))
    print('Largest numerical interval width in nats',round(worst,9))

def product_formula():
    cnt=0
    for rho in product((Fr(0),Fr(1,7),Fr(1,2),Fr(1)),repeat=3):
        p={s:prod(u if s>>i&1 else 1-u for i,u in enumerate(rho)) for s in cube(3)}
        p={s:x for s,x in p.items() if x}
        for a in [Fr(1,2),Fr(1,5)]:
            t=-log(a)
            expect=sum(t*v if v<=a else hb(v)+(1-v)*log1p(-a) for v in rho)
            L,U,M=make_bounds(p,3,a)
            le(L,expect)
            le(expect,U)
            cnt+=1
    print('Product formula comparisons',cnt)
    for n in [2,4,8]:
        t=log(2)
        u=Fr(1,4**n)
        p={0:1-u,(1<<n)-1:u}
        fee=run(p,n,t,tuple(range(n)),Counter())
        eq(fee,t*u)
        need(all(sum(x for s,x in p.items() if s&b==b)<=Fr(1,2**size(b)) for b in cube(n)))
        print('Repeated site law n, price difference/I',n,round(t*(1-1/n),8))

if __name__=='__main__':
    all_laws()
    product_formula()
