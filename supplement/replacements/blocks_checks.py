"""Original-bit Fourier spectra, orthogonal projection, binomial extension and signs."""
from common29 import *

def expand(r,m,U,c):
    b=1<<r
    L=b**m
    N=L*len(U)
    # all input words, laboratory signs on the remaining inputs
    n=N.bit_length()-1
    gates=[gateword(y,m,r) for y in range(L)]
    counts=[size(a) for a in gates]
    pmf=[counts.count(z) for z in range(m+1)]
    rows=[]
    wf=[]
    norms=[]
    for z,v in enumerate(pmf):need(v==comb(m,z)*(b-1)**(m-z))
    for j in range(m+1):
        vals=[projection(j,z,m,b) for z in range(m+1)]
        need(not any(list(finite_diffs(vals))[j+1:]))
        for a,z in zip(gates,counts):
            v=sum(prod(b*int(a>>i&1)-1 for i in subset) for subset in combinations(range(m),j))
            need(v==vals[z])
        row=[x*vals[z] for x in U for z in counts]
        norm=comb(m,j)*(b-1)**j
        F=wht(row)
        for k,h in enumerate(F):
            if h:
                need(m-size(gateword(k%L,m,r))==j)
                c['positive row frequencies']+=1
        need(sum(h*h for h in F)==N*N*norm)
        for row0 in rows:need(sum(x*y for x,y in zip(row,row0))==0)
        if j:
            tail=sum(h*h for k,h in enumerate(F) if 4*size(k)<r*j)
            le(tail/(norm*N*N),exp(-r*j/8))
        rows.append(row)
        wf.append(F)
        norms.append(norm)
    f=[x*par(z0) for x in U for z0 in gates]
    p=Fr(1,b)
    need(Fr(influence(f),N)==Fr(influence(U),len(U))+2*r*m*p)
    le(abs(H(weights(f))-H(weights(U))-m*(eta((1-2*p)**2)+(b-1)*eta(4*p*p))),0)
    rng=Random(119+n)
    if n<=3:tests=signs(n)
    else:
        seq=[f,[-u for u in f],[1]*N]
        for _ in range(10):
            seq.append([u*(-1 if rng.randrange(5)==0 else 1) for u in f])
            seq.append([rng.choice((-1,1)) for i in range(N)])
        tests=seq
    for g in tests:
        co=wht(g)
        h=[Fr(sum(v*U[k//L] for k,v in enumerate(g) if counts[k%L]==z),len(U)*pmf[z])
           for z in range(m+1)]
        full=Fr(sum(x*y for x,y in zip(f,g)),N)
        need(full==sum(Fr(pmf[z],L)*h[z]*(-1)**z for z in range(m+1)))
        a=[Fr(sum(x*y for x,y in zip(g,row)),N*norm) for row,norm in zip(rows,norms)]
        for d in range(m+1):
            poly=[sum(a[j]*projection(j,z,m,b) for j in range(d+1)) for z in range(m+1)]
            need(not any(list(finite_diffs(poly))[d+1:]))
            rem=sum(Fr(v,L)*(u-w)**2 for u,w,v in zip(h,poly,pmf))
            need(rem==sum(s*s*t for s,t in zip(a[d+1:],norms[d+1:])))
            if d==m:need(rem==0)
            high=Fr(sum(z*z for k,z in enumerate(co) if size(k)*4>=r*(d+1)),N*N)
            up=sqrt(high)+exp(-r*(d+1)/16)
            le(sqrt(rem),up)
            # Direct polynomial averaging at the negative rate and two positive ones.
            F0=sum(u*Fr(v,L)*(-1)**z for z,(u,v) in enumerate(zip(poly,pmf)))
            le(abs(full-F0),sqrt(rem))
            for q in [-p/(1-2*p),Fr(0),Fr(1,5)]:
                avg=sum(zval*comb(m,z)*q**z*(1-q)**(m-z) for z,zval in enumerate(poly))
                need(avg==sum(t*comb(m,i)*q**i for i,t in enumerate(finite_diffs(poly))))
                if q<0:need(F0==(1-2*p)**m*avg)
                c['binomial identities']+=1
            c['projections']+=1
        c['signs']+=1
    c['configurations']+=1

def scaled():
    # Analytic parameters only. Logs throughout for probabilities out of binary64 range.
    print('r, lambda, k, N, d, log b, log alias, normalized degree lower / (r lambda)')
    for t in (7,12,20,40,80):
        r=1<<t
        lam=64
        k=r*lam
        N=floor(k/log(r))
        d=floor(sqrt(lam*N)/20)
        need(lam<=N and d<=N)
        B=-lam-N*log(N/lam)/2
        A=-r*(d+1)/16
        if A>B-log(2):
            print(r,lam,k,N,d,format(B,'.5g'),format(A,'.5g'),'rejected, insufficient separation')
            continue
        le(2*d*sqrt(24*e*lam/N),lam)
        slack=2*(B+log1p(-exp(A-B)))/k
        v=(d+1)/(4*lam)*exp(slack)
        le(exp(-2)/80/sqrt(2)*sqrt(r/log(r)),v)
        print(r,lam,k,N,d,format(B,'.5g'),format(A,'.5g'),round(v,6))

if __name__=='__main__':
    c=Counter()
    for r,m,U in [(2,1,[1]),(2,1,[1,-1]),(3,1,[1]),(2,2,[1]),
                  (2,4,[1]),(2,4,[1,1,1,-1]),(3,3,[1,-1]),(4,2,[1])]:
        expand(r,m,U,c)
    print('Exact small expansions and finite projections',dict(c))
    scaled()
