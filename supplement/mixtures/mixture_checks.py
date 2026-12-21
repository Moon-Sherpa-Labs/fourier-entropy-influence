"""Independent word samples. Integer spectra, numerical entropy."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'sampling'))
from common import *

L=log(2)
def h(u):
    return eta(u)+eta(1-u)
def psi(u):
    return L-h((1+max(-1,min(1,u)))/2)
def bits(x):
    while x:
        yield x&-x
        x^=x&-x

def amplitudes(f,A,X):
    return wht(tuple(f[(X&~A)|s] for s in sorted(subsets(A))))

def audit(rows):
    m=len(rows)
    z=len(rows[0])
    n=z.bit_length()-1
    W=[sum(row[s]**2 for row in rows) for s in range(z)]
    M=m*z*z
    need(sum(W)==M)
    entropy=H(W)
    eq(entropy,sum(eta(w/M) for w in W))
    le(sum(H([a*a for a in row]) for row in rows)/m,entropy)
    le(entropy,sum(H([a*a for a in row]) for row in rows)/m+log(m))
    U=cond=pays=observed=0
    epsilons=list(product((-1,1),repeat=m))
    for bit in bits(z-1):
        xs=[s for s in range(z) if not s&bit]
        loss=0
        for e in epsilons:
            folded=[sum((row[s]+t*row[s+bit])**2 for row,t in zip(rows,e))
                    for s in xs]
            need(sum(folded)==M)
            loss+=entropy-H(folded)
        observed+=loss/len(epsilons)
        for s in xs:
            a=[row[s] for row in rows]
            b=[row[s+bit] for row in rows]
            w=[x*x+y*y for x,y in zip(a,b)]
            den=sum(w)
            if not den:
                continue
            u=W[s+bit]/den
            cond+=den/M*h(u)
            d=[2*x*y for x,y in zip(a,b)]
            signed=[sum(t*y for t,y in zip(e,d))/den for e in epsilons]
            score=fsum(psi(x) for x in signed)/len(epsilons)
            need(all(abs(y)<=x for x,y in zip(w,d)))
            for k in (2,3,4,7,10):
                mean=fsum(abs(x)**k for x in signed)/len(epsilons)
                cap=fsum((x/den)**2*abs(y/x)**k for x,y in zip(w,d) if x)
                le(mean,cap)
                if k==2:
                    eq(mean,cap)
            upper=fsum((x/den)**2*psi(y/x) for x,y in zip(w,d) if x)
            le(sum(y*y for y in d)/(2*den*den),score)
            le(score,upper)
            le(upper,2*sum(v*min(x*x,y*y) for x,y,v in zip(a,b,w))/den**2)
            if W[s]*W[s+bit]:
                overlap=sum(x*x*y*y for x,y in zip(a,b))/(W[s]*W[s+bit])
                le(score,overlap*psi(2*sqrt(u*(1-u))))
            else:
                eq(score,0)
            U+=den/M*score
            pays+=sum(v*y*y for v,y in zip(w,b))/(M*den)
    delta=entropy-cond
    le(0,delta)
    eq(observed,cond+U)
    le(U,2*pays)
    if n<=1:
        eq(U,0)
        eq(delta,0)
    return entropy,U,delta

def check(f,m):
    n=len(f).bit_length()-1
    F={}
    C={}
    cases=0
    for mask in cube(n):
        vals=[amplitudes(f,mask,x) for x in subsets((len(f)-1)^mask)]
        out=[audit(rows) for rows in product(vals,repeat=m)]
        cases+=len(out)
        means=[fsum(row[i] for row in out)/len(out) for i in range(3)]
        F[mask]=means[0]
        C[mask]=means[1]-means[2]
    eq(F[len(f)-1],H(weights(f)))
    base=0
    for b in bits(len(f)-1):
        mu=sum(f[x]!=f[x^b] for x in cube(n))/len(f)
        bw=fsum(comb(m,j)*mu**j*(1-mu)**(m-j)*h(j/m) for j in range(m+1))
        eq(bw,F[b])
        base+=bw
    le(base,(1+log(m))*influence(f)/len(f))
    integral=0
    for mask in cube(n):
        k=mask.bit_count()
        eq(C[mask],(k-1)*F[mask]-sum(F[mask^b] for b in bits(mask)))
        if k>=2:
            integral+=C[mask]/((n-1)*comb(n-2,k-2))
    eq(integral+base,H(weights(f)))
    return cases

if __name__=='__main__':
    for m,max_n in ((1,3),(2,3),(3,2)):
        cnt=cases=0
        for n in range(max_n+1):
            for f in signs(n):
                cases+=check(f,m)
                cnt+=1
        print('rows',m,'all dimensions 0 through',max_n,'signs',cnt,
              'ordered mask and sample choices',cases)
    r=Random(5041)
    print('Additional ordered cases, 4 signs on 3 bits, m=3',
          sum(check(r.choices((-1,1),k=8),3) for _ in range(4)))
    print('PASS. Integer Walsh energies, numerical entropy, powers and integrated identities.')
