"""Direct subset entropy, moments, and partial Walsh expansion. All degrees of the test signs."""
from common28 import *
from math import lgamma

def check(f,w,c):
    n=len(w).bit_length()-1
    p=square(w)
    law=Counter()
    for s,x in p.items():law[size(s)]+=x
    I=Fr(total(w),sum(w))
    v=1-law[0]
    if not v:
        need(I==0 and H(w)==0)
        c['constants']+=1
        return
    m=I/v
    L=log(2)
    le(H(law.values()),3*L*I)
    byD={}
    for d,w0 in law.items():
        if not d:continue
        Hd=H([x for s,x in p.items() if size(s)==d])
        byD[d]=Hd
        for k in range(1,d+1):
            M=sum(comb(u,k)*z for u,z in law.items())
            us=Counter()
            agg=0
            for b in cube(n):
                if size(b)!=k:continue
                r=sum(x for s,x in p.items() if b&s==b)
                agg+=r
                part=sum((x for s,x in p.items() if b&s==b and size(s)==d),Fr(0))
                if not part:continue
                us[b]=part/w0/comb(d,k)
                need(part**2<=9**(d-k)*4**(k-1)*r**3)
                # Full derivative using direct averaging, and level projection by a second expansion.
                V=[sum(f[x|u]*par(u) for u in subsets(b)) for x in cube(n) if not b&x]
                need(all(z%2==0 for z in V))
                need(Fr(sum(z*z for z in V),len(f)*(1<<k))==r)
                G=wht(V)
                for j in range(d-k+1):
                    h=[sum(z*par(y&a) for a,z in enumerate(G) if size(a)<=j) for y in range(len(G))]
                    m2=Fr(sum(z*z for z in h),len(h))
                    for power in [2,3,5]:
                        need(Fr(sum(z**(2*power) for z in h),len(h))<=
                             (2*power-1)**(j*power)*m2**power)
                        c['even moments']+=1
                    if j==d-k:
                        r0=Fr(sum(z*z for a,z in enumerate(G) if size(a)==j),len(f)**2)
                        need(r0==part)
                c['partial projections']+=1
            need(agg==M and sum(us.values())==1)
            U=H(us.values())
            le(k/d*(Hd+lgamma(d+1))-lgamma(k+1),U)
            le(U,3*log(M)+2*(-log(w0*comb(d,k))+(d-k)*log(3)+(k-1)*L))
            c['subset entropies']+=1
    eq(H(w),H(law.values())+sum(law[d]*h for d,h in byD.items()))
    for K in range(2,n+3):
        mk=(sum(x*d**K for d,x in law.items())/v)**(1/K)
        b=sum(x*d*d for d,x in law.items())/I/K
        for d,h in byD.items():
            k=min(d,K)
            le(h,3*d*log(e*mk/k)+2*(d/k)*log(v/law[d])+2*log(3)*d*d/k)
        upper=3*L+3*log(e*mk/m*(1+b))+2*(log(3)+L)*(1+b)+4/(e*K*m)
        le(H(w)/I,upper)
        c['moment bounds']+=1

if __name__=='__main__':
    c=Counter()
    for kind,w,f in laws():
        if f is not None:check(f,w,c)
    print('Small signs',dict(c))
    for d in [8,32,128,512]:
        # disjoint parity branches, main order d, other order d^2
        for r in [ceil(d**.5),ceil(4*d*log(d,2))]:
            t=r*log(2)
            # each branch has selector label A. Group by the size of A.
            delta=exp(-t)
            I=(1-delta)*d+delta*d*d+delta*r
            # delta can underflow. Use H <= (2+4t) exp(-t), I >= d for the entropy column.
            logupper=(log(2+4*t)-t-log(d))/log(10)
            def logsum(items):
                h=max(items)
                return h+log(fsum(exp(z-h) for z in items))
            def logmoment(k):
                items=[2*log1p(-delta)+k*log(d)]
                for j in range(r+1):
                    u=lgamma(r+1)-lgamma(j+1)-lgamma(r-j+1)-2*t
                    if j:items.append(u+k*log(d+j))
                    items.append(u+k*log(d*d+j))
                return logsum(items)/k
            need(logmoment(d)+1e-10>=2*log(d)-t/d)
            le(logmoment(2),logmoment(d))
            print('switch, main, selector bits, log10(H/I) upper, second norm/I, order-main norm/I',
                  d,r,round(logupper,5),round(exp(logmoment(2))/I,6),round(exp(logmoment(d))/I,6))
    # Losing the sign condition can already break the derivative inequality on one bit.
    p=Fr(1,16)
    need(p**2>p**3)
    print('One-bit real linear coefficient 1/4, powers',p**2,p**3)
