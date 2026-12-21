"""Independent posterior costs, common tilts and sampled caps for products."""
from cutlib import *

def tilted(rows,s):
    R=L=Z=0.
    for wt,v,k in rows:
        # Shift by minimum degree to prevent loss when s is large.
        m=min(v)
        a={j:x*exp(-s*(j-m)) for j,x in v.items()}
        den=fsum(a.values())
        V=sum(v.values())
        l=s*m+log(V/den)
        Z+=wt*fsum(j*x/den for j,x in a.items())
        L+=wt*l
        R+=wt*fsum((x/den)*(log(x/den)-log(v[j]/V)) for j,x in a.items() if x)
    eq(R,L-s*Z)
    return R,L,Z

def optimum(rows,budget):
    m=fsum(w*min(v) for w,v,k in rows)
    le(m,budget)
    if tilted(rows,0)[2]<=budget+1e-13:return 0.,0.
    if budget<=m+1e-13:
        return fsum(w*log(sum(v.values())/v[min(v)]) for w,v,k in rows),None
    u=1.
    while tilted(rows,u)[2]>budget:
        u*=2
    lo=0.
    for _ in range(50):
        c=(u+lo)/2
        if tilted(rows,c)[2]>budget:lo=c
        else:u=c
    cost,L,Z=tilted(rows,u)
    eq(Z,budget)
    return cost,u

def compare(w,a,cnt):
    m=total(w)/sum(w)
    h=H(w)
    rows=observe(w,a)
    exact=theta=loss=kk=0.
    slack=Fr(0)
    for P,p,table in cuts(w,a):
        for T,(t,v) in table.items():
            z=sum(t.values())
            if not z:continue
            slack+=p*sum((k-min(v))*x for k,x in t.items())/sum(w)
            mass=float(p)*z/sum(w)
            theta+=mass*log(sum(v.values())/z)
            kk+=mass*H(t.values())
            exact+=mass*sum(k*x for k,x in t.items())/z
            # Distinct conditional count truncations, then mix over true k.
            mix=defaultdict(Fr)
            for k,x in t.items():
                den=sum(y for j,y in v.items() if j<=k)
                loss+=mass*x/z*log(sum(v.values())/den)
                for j,y in v.items():
                    if j<=k:mix[j]+=Fr(x*y,z*den)
            need(sum(mix.values())==1)
            need(sum(j*x for j,x in mix.items())<=Fr(sum(j*x for j,x in t.items()),z))
            kl=fsum(y*log(y*sum(v.values())/v[j]) for j,y in mix.items())
            le(kl,fsum(x/z*log(sum(v.values())/sum(y for j,y in v.items() if j<=k)) for k,x in t.items()))
            cnt['observations']+=1
    need(slack>=0 and (slack==0)==(len(polar(w))==1))
    cnt['deterministic' if slack==0 else 'strict slack']+=1
    eq(exact,a*m)
    eq(exact,fsum(pr*k for pr,v,k in rows))
    le(loss,theta+kk)
    le(loss,h)
    for b in (a,2*a,4*a):
        cost,s=optimum(rows,b*m)
        need(s is not None)
        cnt['boundary' if s is None else 'unchanged' if s==0 else 'interior']+=1
        le(cost,theta)
        le(cost,loss)
        le(theta-(1-a+b)*m*log(1/a),cost)
        for u in (0.,log(1/a),1.5,4.):
            le(tilted(rows,u)[1]-u*b*m,cost)
        if s is not None:
            eq(tilted(rows,s)[1]-s*b*m,cost)
    cnt['cases']+=1

def per_copy_example():
    # Two-bit one-point sign: all four labels equally likely. Use a=1/4.
    # At each site if hidden, the completion declares it Bernoulli(1/2).
    # Thus the cap is typically at its reference mean, giving zero rate.
    print('Balanced conditional count cap (exact binomial probabilities)')
    for m in [1,3,8,16,48]:
        cost=0.
        for j in range(2*m+1):
            ph=Fr(comb(2*m,j)*3**(2*m-j),4**(2*m))
            num=0
            for k in range(j+1):
                num+=comb(j,k)
                pk=Fr(comb(j,k),2**j)
                cost+=ph*pk*log(2**j/num)
        le(cost,1.)
        print('copies, mean log price/copy',m,round(cost/m,8))

def convolution(a,b):
    c=Counter()
    for i,x in a.items():
        for j,y in b.items():c[i+j]+=x*y
    return c

def product(w,a,m):
    # Outcome states are (unnormalized count weights, true cap). These are
    # multiplied in the reference laws and summed in the actual cap.
    rows=defaultdict(Fr)
    for P,p,table in cuts(w,a):
        for T,(t,v) in table.items():
            for k,x in t.items():
                rows[tuple(sorted(v.items())),k]+=p*x/sum(w)
    power={(((0,1),),0):Fr(1)}
    for i in range(m):
        nxt=defaultdict(Fr)
        for (v,k),x in power.items():
            for (u,r),y in rows.items():
                d=convolution(dict(v),dict(u))
                nxt[tuple(sorted(d.items())),k+r]+=x*y
        power=nxt
    need(sum(power.values())==1)
    M=0.
    for (v,k),x in power.items():
        allmass=sum(y for j,y in v)
        good=sum(y for j,y in v if j<=k)
        need(good>0)
        M+=x*log(allmass/good)
    return M/m,len(power)

def positive():
    # p on 00 and 11. A single retained member forces the other one.
    # A sign example below uses the 3-bit one-point spectrum.
    for w,lim in [([3,0,0,1],12),(weights([-1]+[1]*7),4)]:
        a=Fr(1,2)
        rate,s=optimum(observe(w,a),float(a)*total(w)/sum(w))
        print('Degree',len(w).bit_length()-1,'rate, tilt',round(rate,9),round(s,9) if s is not None else 'boundary')
        for m in [1,2,lim]:
            cost,states=product(w,a,m)
            le(rate,cost)
            print('copies, exact convolution states, mean log price/copy',m,states,round(cost,8))

if __name__=='__main__':
    cnt=Counter()
    for _,w,f in laws():
        for a in [Fr(1,4),Fr(1,2)]:compare(w,a,cnt)
    print('Three budget choices',dict(cnt))
    per_copy_example()
    positive()
