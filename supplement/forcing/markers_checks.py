from common30 import *
from decimal import Decimal, getcontext
getcontext().prec=60

def permutation(s):
    return 1-s if s in (0,1) else s

def chi(s,x):
    return par(s&x)

def check(k):
    Q=1<<k
    labels=range(1,Q)
    for y in range(Q):
        need({permutation(y^z) for z in labels}==set(range(Q))-{permutation(y)})
    hs=[]
    for s in labels:
        f=[chi(s,permutation(x)) for x in range(Q)]
        for i,a in enumerate(wht(f)):
            need(a==Q*int(i==s)-4*int(bool(i&s&1)))
        hs.append(spec(f))
    if k<=5:
        f=[Q*int(x==permutation(y))-1 for x in range(Q) for y in range(Q)]
        eq(spec(f),log(Q-1)+fsum(hs)/(Q-1))
    return fsum(hs)

for k in range(2,7):
    z=check(k)
    print('k sum of local entropies',k,round(z,8))
    if k==5:eq(z,16*((49/64)*log(64/49)+15/64*log(64)))

def mask(k):
    Q=1<<k
    Y=[0]
    for i in range(1,Q):
        Y+=[s^i for s in Y]
    m=Q-1
    n=2*m
    F=[Q*int(x==permutation(y))-1 for x in Y for y in Y]
    eq(spec(F),log(Q-1)+check(k)/(Q-1))
    W=wht(F)
    need(all(size(s)==Q for s,z in enumerate(W) if z))
    M=[int(x>0) for x in F]
    for x in cube(n):
        need(sum(M[x^(1<<i)] for i in range(n))==2*(1-M[x]))
    print('marker bits vertices count occupied pure degree',n,len(F),sum(bool(x) for x in W),Q)
for k in (2,3):mask(k)

# Finite quotient with a sign bit coupled only on the zero syndrome.
# At the collapsed state y, marker edges contribute l sum_{u!=y} of differences.
q=1/32
R=2*sqrt(q*(1-q))
a=1/(1-q)
for l in (1,2,4,8,64,256,4096,65536,1048576):
    M=32*l
    n=31*l+1
    beta=4*q*M/(M+2+hypot(M+2-4*q,2*R))
    u=-R/(M+2*(1-q)-beta)
    def L(t):return [M*(x-fsum(t)/32)+2*x*(i==0) for i,x in enumerate(t)]
    base=[int(i==0)-q for i in range(32)]
    v=[(1+2*u*x/R)/hypot(1,u) for x in base]
    # Recompute the operator on all 32 values in high precision. Direct
    # binary64 subtraction of near-equal entries loses accuracy at large M.
    qd=Decimal(1)/32
    rd=2*(qd*(1-qd)).sqrt()
    bd=4*qd*M/(M+2+((M+2-4*qd)**2+4*rd**2).sqrt())
    ud=-rd/(M+2*(1-qd)-bd)
    vd=[(1+2*ud*(Decimal(int(i==0))-qd)/rd)/(1+ud**2).sqrt() for i in range(32)]
    avg=sum(vd)/32
    need(max(abs(M*(x-avg)+2*x*(i==0)-bd*x) for i,x in enumerate(vd))<Decimal('1e-45'))
    eq(norm(diff(v,[float(x) for x in vd])),0)
    r=[n*(1-x) for x in v]
    err=norm(diff(r,[2*x/a for x in base]))
    le(err,3/n)
    print('quotient l n*distance linearization error',l,round(norm(r),9),round(err,9))
print('PASS. Quotient checks at large l use 32 values, not full graphs.')
