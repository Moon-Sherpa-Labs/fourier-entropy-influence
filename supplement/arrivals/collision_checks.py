"""Conditional maxima and comparison with residual-state probabilities."""
from process import *
from prefix_checks import examples

def check(f,out):
    n=len(f).bit_length()-1
    N=len(f)
    E=Fr(influence(f),N)
    law=weights(f)
    dynamic=states=mixed=0.
    runs=Counter()
    v=list(f)
    for i in range(n):
        s=1<<i
        stride=2*s
        positions=range(0,N,stride)
        m=len(positions)
        # Count residuals up to global sign, with multiplicity.
        iden=[tuple(f[x]*f[y] for y in range(x,x+stride)) for x in positions]
        occ=Counter(iden)
        for k,x in enumerate(positions):
            flips=sum(f[x+z]!=f[x+z+s] for z in range(s))
            prob=occ[iden[k]]/m
            states+=flips/(s*m)*log(1/prob)
            mixed+=flips/(s*m)*min(2*log(1/prob),164*log(2)*len(occ))
        for A in range(s):
            nodes=[(v[x+A]+v[x+A+s],v[x+A]-v[x+A+s]) for x in positions]
            before=after=localprice=0
            for k,(a,b) in enumerate(nodes):
                c=0
                for a1,b1 in nodes:
                    out['pairs']+=1
                    d=sum(max((a+u*b)**2,(a1+w*b1)**2) for u,w in product([-1,1],repeat=2))
                    v0=4*max(a*a,a1*a1)
                    need(d>=v0)
                    before+=v0
                    after+=d
                    if 4*abs(abs(a1)-abs(a))<=abs(b):
                        c+=1
                        need(d-v0>=3*abs(a*b))
                need(c>=occ[iden[k]])
                localprice+=c*abs(a*b)
                if A:dynamic+=b*b*log(m/c)/(m*stride**2)
            need(3*localprice<=after-before)
            runs[A]+=Fr(localprice,m*m*stride**2)
            out['cuts']+=1
        for x in range(N):
            if not x&s:
                v[x],v[x+s]=v[x]+v[x+s],v[x]-v[x+s]
    for A,z in runs.items():
        need(3*z<=8*Fr(sum(law[A::1<<A.bit_length()]),N*N))
    need(sum(t for A,t in runs.items() if A)*3<=8*E)
    le(dynamic,states)
    entropy=H(law)
    le(entropy,(28/3)*E+2*dynamic)
    le(entropy,(28/3+4*log(33)+4/e)*E+mixed)
    out['signs']+=1
    return states

def main():
    counts=Counter()
    for name,f,w in examples():
        if len(f)>128:continue
        s=check(f,counts)
        if name=='point':
            n=len(f).bit_length()-1
            eq(s*len(f)/(2*n),(n-1)*log(2)/2)
            counts['rare tests']+=1
    print('Independent-copy maxima and near matches',dict(counts))

if __name__=='__main__':main()
