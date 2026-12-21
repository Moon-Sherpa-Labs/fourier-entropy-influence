"""Finite illustrations of the interval construction. Unit bins use natural logs."""
from core import *

def sign_data():
    two=[-1]+[1]*3
    three=[-1]+[1]*7
    need(weights(two)==[4]*4 and weights(three)==[36]+[4]*7)
    need(total(weights(two))==16 and total(weights(three))==48)
    return log(4),log(16/9)

def table(M,pad=True):
    h,l0=sign_data()
    T,delta=.125,1
    b=ceil(M**.75)
    c=ceil(M**.25) if pad else 0
    # f is the two-bit sign, H=h and I=1. Combine its k copies and r additional ones.
    tdist=defaultdict(float)
    lo,hi=M*T,M*(T+delta)
    for k in range(floor(hi/h)+1):
        m=max(0,min(hi,h*(k+1))-max(lo,h*k))/(hi-lo)
        for r in range(b):
            tdist[k+r]+=m/b
    eq(sum(tdist.values()),1)
    # Distribution of degree and nonempty count for c three-bit signs.
    p={(0,0):1}
    for _ in range(c):
        q=defaultdict(int)
        for (d,a),x in p.items():
            for j,v in enumerate([9,3,3,1]):
                q[d+j,a+(j>0)]+=v*x
        p=q
    need(sum(p.values())==16**c)
    P=defaultdict(float)
    margin=1.
    for t,wt in tdist.items():
        if not wt:continue
        # D of t independent two-bit signs is binomial(2t,1/2).
        w=[comb(2*t,j)/(1<<(2*t)) for j in range(2*t+1)]
        Q=[fsum(w[max(0,i-b+1):i+1])/b for i in range(2*t+b)]
        eq(sum(Q),1)
        for (d,a),y in p.items():
            j0=h*(t+2*a)+l0*(c-a)
            if j0:
                margin=min(margin,abs(j0-round(j0)))
            j=floor(j0)
            for i,v in enumerate(Q):
                D=M+b+i-t+d
                need(D>=0)
                P[D,j]+=wt*v*(y/16**c)
    eq(sum(P.values()),1)
    mean=fsum(d*z for (d,j),z in P.items())
    eq(mean,M+b+(b-1)/2+.75*c)
    le(fsum(j*z for (d,j),z in P.items()),h*mean+10*c)
    need(margin>1.e-10)
    m=defaultdict(list)
    v=defaultdict(list)
    allmass=0
    for (d,j),x in P.items():
        if d and ceil(T*d)<=j<ceil(T*d)+d:
            m[d].append(sqrt(x))
            allmass+=x
        if d and j<=2*d*log(d):v[d].append(sqrt(x))
    val=fsum(fsum(z)**2 for z in m.values())/mean
    width=fsum(fsum(z)**2 for z in v.values())/mean
    le(val,delta)
    ref={(d,j):1/(M*b) for d in range(M+b,M+2*b) for j in range(ceil(lo),ceil(lo)+M)}
    err=1-fsum(min(x,P.get(ij,0)) for ij,x in ref.items())
    return b,c,mean,allmass,val,width,err

if __name__=='__main__':
    print('M pad_width three_bit_count mean_degree interval_mass objective upper_bin_sum TV_to_rectangle')
    for M in (8,16,32,64,128,256):
        for pad in (False,True):
            b,c,*x=table(M,pad)
            print(M,b,c,*['%.6f'%z for z in x])
    print('PASS. Exact block numerators. Mixtures, floor margins and ratios are floating diagnostics.')
    print('Without residue smoothing only about 1/ln(4) of unit bins can be hit on long intervals.')
