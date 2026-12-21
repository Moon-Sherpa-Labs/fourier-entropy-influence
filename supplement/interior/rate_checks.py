"""Restrictions, marked labels and the degree-dependent tail via a discrete matching law."""
from quad import *
from functools import lru_cache

def nbits(f):return len(f).bit_length()-1

def restrict(f,word):
    free=[j for j,x in enumerate(word) if not x]
    z=sum(1<<j for j,v in enumerate(word) if v==-1)
    return tuple(f[z+sum(1<<j for a,j in enumerate(free) if s>>a&1)] for s in cube(len(free)))

def law(t):
    return [(Q(0),t/4),(Q(2,3),3*t/8),(-Q(2,3),3*t/8),
            (Q(1),(1-t)/2),(-Q(1),(1-t)/2)]

@lru_cache(None)
def marked(f,t):
    n=nbits(f)
    q=2*t/3
    p0=[Q(0)]*n
    mu=[Q(0)]*n
    h=[0.]*n
    Y=delta=0.
    for row in product(law(t),repeat=n):
        m=prod(l for x,l in row)
        if not m:continue
        x=[x for x,l in row]
        b,u,p=tab(f,x)
        for s in cube(n):
            if not p[s]:continue
            prices=[]
            for j in range(n):
                if not s>>j&1:continue
                i=1<<j
                mass=p[s]*m/q
                r=abs((b[s-i]-x[j]*b[s])/b[s])
                prices.append(smooth(r))
                mu[j]+=mass
                p0[j]+=mass*Q(1,2)**(s.bit_count()-1)
                h[j]+=float(mass)*float(r)**(1/3)*2**(-5*(s.bit_count()-1)/6)
            Y+=float(p[s]*m/q)*sum(prices)
            delta+=float(p[s]*m/q)*max(prices,default=0.)
    need(sum(mu)*len(f)==influence(f))
    le(delta,(6*log(2)+6+2/3)*float(sum(mu)))
    if t==1:
        w=wht(f)
        for j in range(n):
            noise=sum(Q(w[s]**2,len(f)**2)*Q(2,3)**(s.bit_count()-1) for s in cube(n) if s>>j&1)
            need(p0[j]==noise and noise**5<=mu[j]**6)
            le(h[j],mu[j])
    return Y,delta

if __name__=='__main__':
    count=groups=0
    for n in range(4):
        if n<3:rows=signs(n)
        else:rows=[f for j,f in enumerate(signs(n)) if j%19==0]
        for f in rows:
            groups+=1
            for t in (Q(1,1000),Q(1,3),Q(3,4)):
                a=b=0.
                I=0
                for word in product((0,-1,1),repeat=n):
                    m=prod(t if not x else (1-t)/2 for x in word)
                    g=restrict(f,word)
                    y,d=marked(g,Q(1))
                    I+=m*Q(influence(g),len(g))
                    a+=float(m)*y
                    b+=float(m)*d
                need(I==t*Q(influence(f),len(f)))
                y,d=marked(f,t)
                eq(a,float(t)*y)
                eq(b,float(t)*d)
                count+=1
    print('Restriction checks, Y and largest single price',count,'over',groups,'signs including constants')
    print('Marked law computations with degree and mass checks',marked.cache_info().misses)
    # A direct lower comparison for a sublinear deletion on repeated copies of the fair two-bit seed.
    # At zero bias each occupied mark of this seed has price Omega(1).
    for m in (1,2,8,32,96):
        total=0.
        for d in range(2*m+1):
            data=Q(comb(2*m,d),4**m)
            total+=float(data)*(d-int(sqrt(d)))*smooth(1)
        le(0,total)
        le(total,m*smooth(1))
        print('copies',m,'retained fair price per copy %.7g'%(total/m))
    print('PASS. Matched-moment law tests thinning and restriction only. The last example fixes biases to zero.')
