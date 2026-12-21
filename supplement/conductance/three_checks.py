"""Exact one-normal fourth moments versus pairings, and rational constant checks."""
from core import *
from itertools import combinations_with_replacement as tuples
from math import factorial as fact, isqrt

def moments(ds):
    a=[1]
    denom=1
    for d in ds:
        poly={1:[0,1],2:[-1,0,1],3:[0,-3,0,1]}[d]
        b=[0]*(len(a)+d)
        for i,p in enumerate(a):
            for j,q in enumerate(poly):b[i+j]+=p*q
        a=b
        denom*=fact(d)
    value=sum(z*prod(range(1,i,2)) for i,z in enumerate(a) if i%2==0)
    return value,denom

def pairing(ds):
    # Assign 01,02,12 freely, then the remaining incidences force 03,13,23.
    a,b,c,d=ds
    n=0
    for p,q,r in product(range(4),repeat=3):
        i,j,k=a-p-q,b-p-r,c-q-r
        if min(i,j,k)<0 or i+j+k!=d:continue
        num=prod(fact(v) for v in ds)
        den=prod(fact(v) for v in (p,q,r,i,j,k))
        need(num%den==0)
        n+=num//den
    return n

def moments_all():
    # Each pair denotes coefficient times sqrt(radical).
    target={(4,0,0):(3,1),(0,4,0):(15,1),(0,0,4):(93,1),
            (2,2,0):(30,1),(2,0,2):(42,1),(0,2,2):(186,1),
            (3,0,1):(4,6),(1,2,1):(48,6),(1,0,3):(36,6)}
    count=0
    for ds in tuples([1,2,3],4):
        a,b=moments(ds)
        need(a==pairing(ds))
        key=tuple(ds.count(i) for i in (1,2,3))
        c,r=target.get(key,(0,1))
        mult=24//prod(fact(v) for v in key)
        need(a>=0 and (a*mult)**2==b*c*c*r)
        count+=1
    print('Moment and pairing expansions exactly agree for',count,'sorted degree lists.')

def series(x):
    # All required x are positive below four.
    t=s=Fr(1)
    for j in range(1,21):
        t*=x/j
        s+=t
    return s,s+2*t*x/21

def constants():
    def lnq(x):
        u=(x-1)/(x+1)
        a=2*sum(u**(2*k+1)/(2*k+1) for k in range(9))
        return a,a+2*u**19/(19*(1-u*u))
    ll,lh=lnq(Fr(2))
    m,n=lnq(Fr(4,3))
    lo,hi=Fr('4.719'),Fr('4.721')
    b=Fr(10,3)
    need(lo<b+2*ll<b+2*lh<hi)
    need((hi+2)*b>hi*hi)
    need(2*hi/(hi-2)+2*(1-8/(lo-2)**2)>Fr('3.3'))
    need((54*ll+36*m)/11>Fr(13,3))
    r=Fr(16,27)
    need(74-76*r<29 and -67-80*r+54*r*r<-94 and 80-108*r==16)
    need(29**2<Fr('2.5')*376 and 2*29*16<3*376 and 16**2<376)
    t=Fr(11,5)
    w=Fr('22.5')
    need(w*t==Fr('49.5') and w*t*t/2==Fr('54.45') and w*t**3/6>=39)
    need(Fr('2.25')-Fr('.25')-Fr('.55')>0)
    # pi=4(atan(1/2)+atan(1/3)), use a lower partial series.
    pi0=4*sum((-1)**i*Fr(1,q)**(2*i+1)/(2*i+1) for i in range(8) for q in (2,3))
    need(2/(pi0*series(Fr('.237'))[0])<Fr('.51'))
    need(Fr('.239')/2<Fr('.12') and (1-Fr('.237'))**2/6<Fr('.098'))
    need(series(t*r)[1]<Fr('3.7') and series(t)[1]<Fr('9.1'))
    need(Fr('.51')*(1+Fr('.12')*Fr('3.7')+Fr('.098')*Fr('9.1'))<Fr('1.2'))
    need(w*Fr('1.2')==27<series(Fr('3.3'))[0])
    print('Exact rational tangent, quadratic, exponential and normalization bounds passed.')

def powers(v):
    n=len(v).bit_length()-1
    scale=dot(v[0],v[0])
    m=len(v)
    q=[]
    for j in (1,2,3):
        u=[tuple(prod(x) for x in product(row,repeat=j)) for row in v]
        a=vec_weight(u)
        need(sum(a)==m*m*scale**j)
        raw=[sum(dot(v[x],v[x^r])**j for x in cube(n)) for r in cube(n)]
        need(a==wht(raw))
        q.append(a)
    need(all(4*z>=3*x*scale**2 for x,z in zip(q[0],q[2])))
    le(.75*H(q[0]),H(q[2]))

def polynomial():
    best=(-1,None)
    beta=.237722662349
    a=2/pi*exp(-beta)
    c=[a,a*beta/2,a*(1-beta)**2/6]
    count=0
    for i in range(101):
        for j in range(101-i):
            x,y,z=(100-i-j)/100,i/100,j/100
            v=16*y/27+z
            m=3*x*x+15*y*y+93*z*z+30*x*y+42*x*z+186*y*z+sqrt(6*x*z)*(4*x+48*y+36*z)
            g=8*x*x+15*y*y+138*z*z+90*x*y+92*x*z+246*y*z
            eq(g,8+74*y+76*z-67*y*y+80*y*z+54*z*z)
            le(m,g)
            le(g,10.5+79*v+55*v*v)
            div=sum(u*log(u/w) for u,w in zip([x,y,z],c) if u)
            need(log(m)-div<3.3)
            best=max(best,(log(m)-div,(x,y,z)))
            count+=1
    need(best[0]>4-log(3))
    print('Numerical grid:',count,'mixtures. Largest log moment minus charge %.9f at'%best[0],best[1])
    print('Original Jensen allowance %.9f too small.'%(4-log(3)))

if __name__=='__main__':
    moments_all()
    constants()
    polynomial()
    rng=Random(237)
    for n in range(1,6):
        for v in vec_cases(n,rng,36):powers(v)
    print('Exact tensor and power kernels on 180 planar fields. Entropy comparison numerical.')
