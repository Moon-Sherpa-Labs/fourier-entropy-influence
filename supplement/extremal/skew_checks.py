"""Direct parity moves and a compressed calculation for the interference example."""
from math import fsum,log2
from collections import Counter

def need(ok,msg):
    if not ok: raise ArithmeticError(msg)

def walsh(v):
    a=list(v)
    h=1
    while h<len(a):
        for j in range(0,len(a),2*h):
            for i in range(j,j+h):
                a[i],a[i+h]=a[i]+a[i+h],a[i]-a[i+h]
        h*=2
    return a

def transform(v,m):
    # Block matrix [[0,1],[1,1]] on consecutive binary pairs.
    out=0
    for i in range(0,m,2):
        a=(v>>i)&1
        b=(v>>(i+1))&1
        out|=(b+2*(a^b))<<i
    return out

def phase(x): return (-1)**x.bit_count()
def F(y,m):
    u=y>>m
    v=y%(1<<m)
    return -1 if phase(u&v)==phase(u&transform(v,m))==1 else 1

def formula(m):
    D=1<<m
    N=D**2
    rows=Counter({-3*D//2:(N+3*D)//4-1,D//2:3*(N-D)//4})
    rows[N//2-3*D//2]+=1
    return rows

def direct(m):
    D=1<<m
    N=D*D
    vals=[F(y,m) for y in range(N)]
    coeff=walsh(vals)
    for v in range(D):
        w=transform(v,m)
        need(transform(w,m)==w^v and transform(w^v,m)==v,'order three')
    need(Counter(coeff)==formula(m),'multiplicities')
    for st,a in enumerate(coeff):
        s=st>>m
        t=st%D
        need(a==(N//2 if not st else 0)+(D//2 if F(st,m)==1 else -3*D//2),'dual signs')
    def truth(i,after):
        x=i%8
        y=i>>3
        if y==0: return 1 if after else phase(x)
        return vals[y]*phase(x)*(-1 if x%4==0 else 1)
    before=walsh(truth(i,False) for i in range(N*8))
    after=walsh(truth(i,True) for i in range(N*8))
    for j,c in enumerate(coeff):
        need(after[j*8+7]==4*(c+1) and before[j*8+7]==4*(c+3),'source')
        need(after[j*8]==8 and before[j*8]==0,'destination')
        need(after[j*8+1:j*8+7]==before[j*8+1:j*8+7],'rest')
    if m<=4:
        # Ratio of integer powers is exp2[(size)^2 * entropy drop].
        from math import prod
        def factor(L):
            # Common positive sixteenth root of the full power product.
            # Every numerator in these two sectors is divisible by four.
            need(all(a%4==0 for a in L),'common power')
            return prod((a*a)**((a*a//16)*c) for a,c in Counter(map(abs,L)).items() if a)
        # Include the source and destination only, all other terms cancel.
        a=factor(before[7::8])
        b=factor(after[7::8]+after[0::8])
        need((b>a)==(sample(m)>0),'sign of entropy change')
        need((m==2 and b<a) or (m==4 and b>a),'opposite signs at small dimensions')
    print('m',m,'direct entries',N*8,'complete Walsh pair matched')

def sample(m):
    # Evaluate phi(r+1)-phi(r) stably, with scaled r.
    # log1p avoids cancellation in the exceptional large ratio.
    from math import log1p,log
    def diff(r):
        if r in (0,-1):return 0.
        if abs(r)<2:
            def phi(x):return -2*x*x*log2(abs(x))
            return phi(1+r)-phi(r)
        return -2*((2*r+1)*log2(abs(r))+(1+r)**2*log1p(1/r)/log(2))
    D=2**m
    return fsum(c*diff((v+1)/2) for v,c in formula(m).items())/D**3

if __name__=='__main__':
    for m in (2,4,6,8):direct(m)
    for m in (2,4,6,8,12,16,24,32,48):
        print('m',m,'entropy loss / sqrt(mu)',round(sample(m),9))
    limit=.75*log2(3)
    need(abs(sample(48)-limit)<1.e-9,'asymptotic sample')
    print('limit',round(limit,9))
    print('PASS. Walsh integers. Entropy signs by integer powers for m=2,4. Decimal estimates only otherwise.')
