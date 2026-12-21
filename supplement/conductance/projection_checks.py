"""Numerical angular averages evaluated by splitting the circle at every flip."""
from core import *
from math import atan2, acos, erfc

alpha=2/pi

def P(r,b):
    scale=sum(r)
    return fsum(eta(t/scale)+b*t/scale for t in r[1:])

def circle(v):
    n=len(v).bit_length()-1
    scale=dot(v[0],v[0])
    V=fsum(sqrt(vec_dist(v[x],v[y])/scale) for x,y,i in edges(n))/len(v)
    J=fsum(2*acos(dot(v[x],v[y])/scale)/pi for x,y,i in edges(n))/len(v)
    le(J,V)
    cuts=sorted({0.,2*pi}|{(atan2(y,x)+a*pi/2)%(2*pi) for x,y in v for a in (-1,1)})
    C=cost=0.
    raw=vec_wht(v)
    w=vec_weight(v)
    z=[0.]*len(v)
    p=[0.]*len(v)
    for a,b in zip(cuts,cuts[1:]):
        if abs(b-a)<1e-12: continue
        t=(a+b)/2
        f=[1 if x*cos(t)+y*sin(t)>=0 else -1 for x,y in v]
        m=(b-a)/(2*pi)
        C+=m*P(weights(f),3)
        cost+=m*influence(f)/len(f)
        # E G over the angular sector uses mean Gaussian radius sqrt(pi/2).
        g=(sin(b)-sin(a),cos(a)-cos(b))
        for j,t in enumerate(wht(f)):
            s=t/len(f)
            p[j]+=m*(eta(s*s)+3*s*s)
            if w[j]:
                z[j]+=s*sqrt(pi/2)*dot(g,raw[j])/(2*pi*sqrt(w[j]))
    eq(cost,J)
    for j,u in enumerate(w):
        t=alpha*u/sum(w)
        eq(z[j],sqrt(t))
        le(t+eta(t),p[j])
    le(alpha*P(w,1+log(1/alpha)),C)
    le(alpha*(H(w)+(1-w[0]/sum(w))*log(1/alpha)),C)

def tails():
    # X=sign(Z) times a bounded step function of |Z|. Includes sign cancellations.
    rng=Random(233)
    s=[0,.1,.5,1,1.75,2,2.5,4,8,12,100]
    M=[erfc(x/sqrt(2))-erfc(y/sqrt(2)) for x,y in zip(s,s[1:])]
    C=[sqrt(alpha)*(exp(-x*x/2)-exp(-y*y/2)) for x,y in zip(s,s[1:])]
    eq(sum(M),1)
    eq(sum(C),sqrt(alpha))
    count=0
    for v in [[float(x>=i) for x in s[:-1]] for i in s]+[
             [rng.choice([1,-1,0,1e-4,.2,-.2,1e-10]) for _ in M] for j in range(300)]:
        a=fsum(x*x*m for x,m in zip(v,M))
        p=dot(v,C)**2
        lhs=fsum(m*(eta(x*x)+3*x*x) for x,m in zip(v,M))
        if a and p:
            need(p<=a*(1+1e-10))
            need(lhs>=(eta(p)+p)*(1-1e-10))
            need(lhs>=(p*(2.5-log(a)-log(945)/4)+a/2)*(1-1e-10))
        count+=1
    return count

def main():
    need(945*16*3**10 < 8**10)
    print('Gaussian inequality slack at stated constants: %.10f'%(2.5-log(2)-log(945)/4))
    print('Piecewise Gaussian profiles including cutoff tails and sign changes:',tails())
    rng=Random(233)
    count=0
    for n in range(4):
        for f in signs(n):
            circle([(x,0) for x in f])
            count+=1
    for n in range(1,7):
        for v in vec_cases(n,rng,48):
            circle(v)
            count+=1
    print('Circle integrations, all Walsh entries, costs and inequalities:',count)
    print('Includes 278 sign fields through 3 bits. Gaussian tests are numerical.')

if __name__=='__main__':main()
