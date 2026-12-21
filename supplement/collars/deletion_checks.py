"""Directly compare the X and Z children with the loss equations."""
from field import *

def check(kind,v,a):
    count=minus=plus=odd=0
    xlaw=mixed(v,0)
    for i in range(a.n):
        ibit=1<<i
        for Z in (False,True):
            children=[stats(w) for w in child(v,i,Z) if any(map(wd,w))]
            mass=sum(y.W for y in children)
            eq(mass,(1+int(Z))*a.W)
            eq(a.I-fsum(y.I*y.W/mass for y in children),a.i[i])
            loss=a.Q-fsum(y.Q*y.W/mass for y in children)
            rest=(a.N-1)^ibit
            obj=0
            for j in range(a.n):
                if j==i:continue
                jbit=1<<j
                mix=mixed(v,jbit+(ibit if Z else 0))
                l,h=local(mix,jbit)
                idx=j-int(j>i)
                eq(l,sum(y.l[idx]*y.W/mass for y in children))
                eq(h,sum(y.h[idx]*y.W/mass for y in children))
                correction=l-a.l[j]
                minus+=correction<-1e-10
                plus+=correction>1e-10
                obj+=correction
                if not Z:eq(correction,0.)
                if kind=='sign' and Z:
                    faces=sum(prod(v[x^b][0] for b in (0,ibit,jbit,ibit+jbit))<0
                              for x in range(a.N) if not x&(ibit+jbit))
                    frac=4*faces/a.N
                    eq(l,.5*log(2)*frac)
                    eq(h,log(2)*frac)
                    odd+=faces
            if Z:
                predicted=binary(a.i[i])-a.l[i]+obj
            else:
                J=H(marginal(xlaw,ibit))+H(marginal(a.p,rest))-H(mixed(v,rest))
                le(0,J)
                le(J,2*a.i[i])
                predicted=a.H-H(marginal(a.p,rest))+J-a.l[i]
            eq(loss,predicted)
            count+=1
    return count,minus,plus,odd

def perturb(v,a):
    if a.I==0:return 0
    c=a.H/a.I
    if c<2*log(2)-1e-10:return 0
    z=[-log(p)-k.bit_count()*c if p else 0. for k,p in enumerate(a.p)]
    V=dot(a.p,[t*t for t in z])
    need(V>0)
    t=.00001
    w=wht([u[0] for u in v])
    moved=stats([(x,) for x in wht([b*(1+t*e) for e,b in zip(z,w)])])
    need(moved.Q>c*moved.I)
    le(abs((moved.H-c*moved.I)/t-2*V),.005*(1+V))
    return 1

def main():
    out=Counter()
    for kind,v in families():
        a=stats(v)
        out.update(dict(zip(['splits','negative','positive','odd faces (ordered)'],check(kind,v,a))))
        if kind=='sign':out['sign perturbations']+=perturb(v,a)
    print('Mixed measurements',dict(out))
    f=[(-1,),(1,),(1,),(1,)]
    a,b=child(f,0,True)
    z=[a[0],b[0],a[1],b[1]]
    for u in (f,z):
        s=stats(u)
        d=local(mixed(u,3),2)[0]-s.l[1]
        eq(d,(1 if u is f else -1)*.5*log(2))
        print('Signed correction in bits',round(d/log(2),6))
    for r in (1,2,3,4):
        for k in (2,4,8,12,16):
            v=[((1<<k)+(-1)**x.bit_count(),) for x in cube(r)]
            a=stats(v)
            p=1/(1+4**k)
            eq(a.I,r*p)
            target=(1-r)*log(1/p)/r-(1-p)*log1p(-p)/(r*p)
            approx=(eta(p)-(1-p)*log1p(-p)-a.L)/a.I
            eq(approx,target)
            if k==16:print('Degree',r,'rare parity perturbation, stabilized Q/I',round(approx,6))

if __name__=='__main__':
    main()
