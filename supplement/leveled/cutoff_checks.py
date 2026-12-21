"""Adversarial diagnostics. Exact counts unless a real log, exp or norm is used."""
from walklib import *
from math import isqrt

def ceilroot(d):
    return isqrt(d-1)+1

# Review claims about parity, dummy bits, the two-bit dictator and finite d.
d=10000
M=ceilroot(d)
w=M*log(d)
m=floor(d-4*w-1)
need(m==6314 and 20*w>d)
print('At d=10000: m for I0=1 is',m,'20w =',format(20*w,'.6f'))
for f in ((-1,1),(-1,1,-1,1)):
    k=len(f).bit_length()-1
    S=[sum(f[x]!=f[x^(1<<i)] for i in range(k)) for x in cube(k)]
    need(set(S)=={1})
    need(1+m*min(S)==1+m*max(S)==6315)
    print('Example seed dimension',k,'minimum and maximum product sensitivity 6315, amplitude 1')

# One-site coarea and T comparisons on the full half-integral grid on two bits.
coarea=0
def P3(w):
    return fsum(3*x+eta(x) for x in w[1:])
for g in product(range(-2,3),repeat=4):
    p=[t/64 for t in weights(g)]
    mass=sum(p)
    T=mass*H(p) if mass else 0
    le(T,P3(p))
    threshold=[tuple(1 if u>=t else -1 for u in g) for t in range(-1,3)]
    need(all(sum(b[x] for b in threshold)==2*g[x] for x in range(4)))
    need(sum(influence(b) for b in threshold)==2*sum(abs(g[x]-g[y]) for x,y,i in edges(2)))
    le(P3(p),fsum(P3([t/16 for t in weights(b)]) for b in threshold)/4)
    for b in threshold:
        if not mass:continue
        q=[u/16 for u in weights(b)]
        delta=sum(abs(z/mass-t) for z,t in zip(p,q))/2
        le(delta,2*sqrt(sum((u/2-v)**2 for u,v in zip(g,b))/4))
        le(abs(T-H(q)),binary(min(delta,1))+(delta+1-mass)*log(4))
    coarea+=1
print('All half-integral tables on two bits, four layer-cake signs each:',coarea)

# Symbolic sensitivity values on product seeds. The possible neighbors are
# deliberately overcounted by including every sensitivity within k of the base.
cases=pairs=zeroPairs=rare=0
for k,I in [(1,Fr(1)),(2,Fr(1)),(3,Fr(3,4)),(3,Fr(3,2)),(5,Fr(5,16))]:
    for d in (10000,1000000,100000000):
        M=ceilroot(d)
        w=M*log(d)
        m=floor((d-4*w-1)/float(I))
        center=1+m*I
        need(1+m*k+d<=d*d and m>0 and k<log(d))
        need((1+m*k)*k/M+14*w<=20*w)
        def amplitude(s):
            return max(0,M-ceil(max(0,abs(s-float(center))-w)))
        test={1,1+m*k,d-1,d,d+1,d+k}
        for side in (-1,1):
            for end in (0,M//2,M):
                x=floor(float(center)+side*(w+end))
                test.update(range(x-k-2,x+k+3))
        for i in sorted(test):
            if not 1<=i<=1+m*k:continue
            a=amplitude(i)
            if a:need(i<=d-k and d-i<=7*w)
            if i>d:need(a==0)
            for j in range(max(1,i-k),min(i+k,1+m*k)+1):
                b=amplitude(j)
                need(abs(a-b)<=k)
                if max(i,j)>d:
                    need(a==b==0)
                    rare+=1
                if (a>0)!=(b>0):zeroPairs+=1
                pairs+=1
        cases+=1
need(rare and zeroPairs)
print('Taper parameter examples:',cases,'neighbor sensitivity pairs:',pairs,
      'one amplitude zero:',zeroPairs,'over cap:',rare)
print('These test the edge estimates only. No uniform finite seed or tail threshold asserted.')

# Witness for the rare high sensitivity and every common threshold.
# For each d use exact rational thresholds at grid values and interval midpoints.
thresholds=0
for d in (36,100,400,1024,10000,65536):
    r=ceil(d*log(d))
    M=ceilroot(d)
    need(r<=d*d-d and 2*r/M<=20*M*log(d) and 2<=log(d))
    le(-r*log(2)+log(M+1)+M*log(r),-log(d)**1.5)
    A=[min(M,2*j-1) for j in range(M+1)]
    need(0 not in A and A[0]<0<A[1] and A[-1]==M)
    # threshold t=u/(2M); every possible change, including exact equality.
    for u in range(-2*M+1,2*M):
        b=[(2*v if u>=0 else -2*v)>=u for v in A]
        J=[j for j in range(M) if b[j]!=b[j+1]]
        need(len(J)==1 and r-J[0]>=r-M)
        if u==4:need(J==[1]) # proposed 2/M
        thresholds+=1
    print('d',d,'r',r,'common-threshold heavy lower bound',r-M,
          'zero threshold total at j=0',d+r)
print('Common-threshold grid values and intervals tested:',thresholds)
