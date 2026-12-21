"""Finite adaptive report trees with independent forward and transform laws."""
from process import *

def gain(p,c):
    if p==0 or p==1:return 0.
    return binary(p)-(1-c*p)*binary((1-c)*p/(1-c*p))

def check(v,policy,counts):
    h=stats(v)
    base=h.N*h.W
    prior={s:Fr(z,base) for s,z in enumerate(vec_weight(v)) if z}
    energy=sum((s.bit_count()*z for s,z in prior.items()),Fr(0))
    covered=Fr(0)
    H0=H1=H2=DA=0.
    stack=[(v,1,prior,0,h.N-1,0,0)]
    while stack:
        u,d,post,seen,openbits,partial,depth=stack.pop()
        mass=sum(post.values(),Fr(0))
        need({s|seen:Fr(w,base*d*d) for s,w in enumerate(vec_weight(u)) if w}==post)
        need(all(s&~openbits==seen for s in post))
        if mass==0:
            counts['zero']+=1
            continue
        if not openbits:
            need(len(post)==1 and seen in post)
            counts['leaf']+=1
            continue
        sites=[j for j in range(h.n) if openbits&(1<<j)]
        i=sites[0] if policy==0 else sites[(depth+3*seen+partial.bit_count())%len(sites)]
        bit=1<<i
        a,b,t=(0,1,1) if policy==0 or partial&bit else ((3,4,5) if seen%2 else (4,3,5))
        c=Fr(b*b,t*t)
        counts['partial' if c<1 else 'full']+=1
        minus=[]
        plus=[]
        points=[]
        joint=sum((z for s,z in post.items() if s&bit),Fr(0))
        pi=joint/mass
        covered+=joint*c
        H2+=mass*gain(pi,c)
        l0=l1=0.
        for x,f in enumerate(u):
            g=u[x^bit]
            minus.append(tuple(t*(r+s)+a*(r-s) for r,s in zip(f,g)))
            plus.append(tuple(b*(r-s)*(-1 if x&bit else 1) for r,s in zip(f,g)))
            if x&bit:continue
            w=Fr(wd(f)+wd(g),h.W*d*d)
            Q=Fr(wd(diff(f,g)),2*h.W*d*d)
            if not Q:continue
            l0+=Q*c*log(w/Q)
            l1+=w*gain(Q/w,c)
            points.append((Q,log(w/Q)))
        need(sum(z for z,_ in points)==joint)
        le(l0,l1)
        le(l1,l0+c*joint)
        le(l1,mass*gain(pi,c))
        H0+=l0
        H1+=l1
        if joint:
            pairs=[(z,log(1+prior.get(s^bit,0)/prior[s])) for s,z in post.items() if s&bit]
            need(sum(z for z,y in pairs)==joint)
            le(sum(float(z)*exp(y)*float(pi) for z,y in pairs),joint)
            le(sum(float(z)*exp(y)*float(pi) for z,y in points),joint)
            DA+=sum(float(c*z*q/joint)*abs(y-x) for z,y in pairs for q,x in points)
            counts['mark terms']+=len(pairs)*len(points)
        hit={s:z*c for s,z in post.items() if s&bit}
        miss={s:z-hit.get(s,0) for s,z in post.items() if z>hit.get(s,0)}
        stack.append((minus,d*2*t,miss,seen,openbits^bit if c==1 else openbits,partial|bit,depth+1))
        stack.append((plus,d*2*t,hit,seen|bit,openbits^bit,partial,depth+1))
    need(covered==energy)
    eq(H2,h.H)
    le(H1,h.H)
    le(h.H-H1,2*h.I-h.T)
    le(H0,H1)
    le(h.H-H0,3*h.I-h.T)
    D=h.H-sum(local(h.p,1<<i)[1] for i in range(h.n))
    le(DA,8*h.I+D)
    counts['trees']+=1
    return DA/h.I if h.I else 0.

def main():
    for policy in (0,1):
        counts=Counter()
        worst=max(check(v,policy,counts) for kind,v in families())
        print('policy',policy,dict(counts),'largest observed absolute error expectation',round(worst,7))
    print('Exact path laws, occupied mass and energy. Entropy and absolute errors numerical.')

if __name__=='__main__':main()
