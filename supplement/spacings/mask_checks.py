"""Independent derivative computation, count cap, likelihood and sign comparisons."""
from cutlib import *

def derivative(f,P,T):
    d=len(f)
    clear=(d-1)^T
    u={x:sum(par(y)*f[x|y] for y in subsets(T)) for x in subsets(clear)}
    if T:need(all(t%2==0 for t in u.values()))
    # Transform just P in the derivative. Unmeasured sites remain spatial.
    z=clear^P
    result=Counter()
    for r in subsets(z):
        for s in subsets(P):
            b=sum(par(s&j)*u[r|j] for j in subsets(P))
            result[s.bit_count()]+=b*b*(1<<z.bit_count())
    return +result

def check(w,f,a,cnt):
    h=H(w)
    N=sum(w)
    I=total(w)/N
    norm=change=totalmass=Fr(0)
    c=count=cost=loss=empty=theta=0.
    for P,prob,table in cuts(w,a):
        mr=Fr(0)
        for T,(exact,cover) in table.items():
            t=T.bit_count()
            W=sum(cover.values())
            q=sum(exact.values())
            ref=a**t*sum(x*a**k for k,x in cover.items())/N
            mr+=ref
            if f is not None and a==Fr(1,4):
                need(derivative(f,P,T)==cover)
                cnt['partial transforms']+=1
            if not q:continue
            c+=prob*eta(q/N)
            theta+=prob*q/N*log(W/q)
            for k,x in exact.items():
                V=sum(y for j,y in cover.items() if j<=k)
                need(x<=V<=W)
                need(ref*N>=a**(k+t)*V)
                wt=prob*x/N
                change+=wt*a**(k+t)*V/q # Both V and q are integer weights with the same denominator.
                totalmass+=wt
                count+=prob*eta(x/N)
                cost+=wt*log(N/V)
                loss+=wt*log(W/V)
                if not T:empty+=wt*log(W/V)
                cnt['triples']+=1
        cnt['mask normalizations not one']+=int(mr!=1)
        norm+=prob*mr
    need(totalmass==norm==1 and change<=1)
    le((1-a)*h,c)
    le(c+I*log(a),cost)
    le(cost,count)
    le(count,h)
    le(loss,theta+count-c)
    le(empty,a*I)
    if f is not None:
        le((.5-float(a))*h+(log(a)-float(1-a)*log(2))*I,loss)
        if a==Fr(1,4):le(h,4*loss+11*log(2)*I)
    cnt['cases']+=1

if __name__=='__main__':
    cc=Counter()
    for _,w,f in laws():
        for a in (Fr(1,4),Fr(1,2),Fr(2,3)):check(w,f,a,cc)
    print('Finite mask calculations',dict(cc))
