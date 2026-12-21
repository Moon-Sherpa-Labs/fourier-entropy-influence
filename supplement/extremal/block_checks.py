"""Finite checks for projected frequencies, optimized disagreement and coverage."""
from math import log, log2, fsum
from fractions import Fraction as Q
from itertools import product
from skew_checks import need,walsh,phase
from verify import exact_sign,point_terms
from moves import benchmark

def entropy(t):
    return fsum(-float(q)*log2(float(q)) for q in t if q)

def subspaces(n):
    found={(0,)}
    queue=list(found)
    while queue:
        U=queue.pop()
        for a in range(1<<n):
            if a in U:continue
            V=tuple(sorted(U+tuple(x^a for x in U)))
            if V not in found:
                queue.append(V);found.add(V)
    return sorted(found)

def examine(f,A,spectrum):
    N=len(f);n=N.bit_length()-1;m=len(A)
    classes={}
    for j in range(N):
        beta=tuple(phase(j&a) for a in A)
        classes[beta]=classes.get(beta,0)+spectrum[j]**2
    need(len(classes)==m,'dual size')
    rows=[]
    for x in range(N):
        row=[sum(f[x^a]*c for a,c in zip(A,beta))**2 for beta in classes]
        need(sum(row)==m*m,'coset Parseval')
        rows.append(row)
    need([N*sum(t) for t in zip(*rows)]==[p*m*m for p in classes.values()],'projected law')
    mean=fsum(entropy([v/(m*m) for v in row]) for row in rows)/N
    H=entropy([v/(N*N) for v in classes.values()])
    I=sum(sum(f[x]!=f[x^(1<<i)] for x in range(N)) for i in range(n) if 1<<i not in A)/N
    loss=H-mean
    D=0;B=0;hits=0
    affine=all(max(row)==m*m for row in rows)
    for x in range(N):
        for i in range(n):
            y=x^(1<<i)
            r=min(sum(f[x^a]!=s*f[y^a^b] for a in A) for b in A for s in (1,-1))
            D+=r
            if affine:
                mismatch=any(f[x]*f[y]*f[x^a]*f[y^a]<0 for a in A)
                need(mismatch==(rows[x]!=rows[y]),'affine mismatch')
                B+=int(mismatch)
                hits+=int(mismatch and f[x]!=f[y])
    need(D<=I*m*N and -1.e-10<=loss<=2*D/(m*N*log(2))+1.e-10,'optimized mismatch')
    if affine:
        need(B==2*hits and H<=B/N+1.e-10,'local charge')
    return H,mean,loss,I,affine,B

def all_small():
    n=3;N=8
    spaces=subspaces(n)
    need(len(spaces)==16,'all subspaces')
    affine=tests=splits=partitions=improved=0
    coordinate={tuple(x for x in range(N) if not x&~t):t for t in range(N)}
    for f in product((-1,1),repeat=N):
        a=walsh(f)
        H=entropy([(v/N)**2 for v in a])
        I=sum(i.bit_count()*v*v for i,v in enumerate(a))/(N*N)
        local={}
        for A in spaces:
            h,hc,J,O,aff,b=examine(f,A,a)
            tests+=1;affine+=int(aff)
            if A not in coordinate:continue
            t=coordinate[A]
            direct=all(f[x]*f[x^i]*f[x^j]*f[x^i^j]>0
                       for i in (1,2,4) if i&t for j in (1,2,4) if i<j and j&t for x in range(N))
            need(aff==direct,'square criterion')
            local[t]=h,hc,J,O,aff,b
        for blocks in ((1,6),(2,5),(3,4),(1,2,4),(7,)):
            parts=[local[t] for t in blocks]
            M=sum(v[0] for v in parts)-H
            need(M>=-1.e-10,'block dependence')
            J=sum(v[2] for v in parts)
            gap=H-sum(v[1] for v in parts)
            need(abs(gap+M-J)<1.e-10,'entropy budget')
            if all(v[4] for v in parts):
                cost=sum(v[5] for v in parts)/N
                need(H<=cost+1.e-10 and cost<=2*(len(blocks)-1)*I+1.e-10,'affine groups')
                partitions+=1
                improved+=int(cost<2*(len(blocks)-1)*I-1.e-10)
            splits+=1
    print('3-bit signs times subspaces',tests,'affine systems',affine,
          'partition checks',splits,'affine covers',partitions,'strict local savings',improved)

def saturation():
    for n in range(1,7):
        N=1<<n
        f=[-1]+[1]*(N-1)
        a=walsh(f)
        I=sum(s.bit_count()*p*p for s,p in enumerate(a))
        v=N*N-a[0]*a[0]
        sat=[]
        for U in range(N):
            points=[t for t in range(N) if t&U==t]
            values=[sum(phase(t)*f[y^t] for t in points) for y in range(N) if not y&U]
            c=sum(p*p for s,p in enumerate(a) if U&s==U)
            need(c*len(points)**2*len(values)==sum(b*b for b in values)*N*N,'containment')
            if all(abs(b) in (0,len(points)) for b in values):
                sat.append(U)
        need(set(sat)=={0}|{1<<i for i in range(n)},'saturation coverage')
        m=sum(w*w*max(t.bit_count() for t in sat if t&s==t) for s,w in enumerate(a))
        need(m==v and Q(v,I)==Q(2*(N-1),n*N),'mean coverage')
        need(benchmark(n)*(m-I/2)<=I+(3/log(2)-1)*v+1.e-9,'saturation inequality')
        if n>1:
            terms=[(x,t*2*(N//2)*(n-1)) for x,t in point_terms(N)]
            terms+=[(x,-t*2*N*n) for x,t in point_terms(N//2)]
            need(exact_sign(terms)>0,'strict increase in finite comparisons')
        print('point n',n,'coverage / I',Q(v,I))
    for r in range(1,6):
        d=1<<r
        f=[phase(x&y) for y in range(d) for x in range(d)]
        need(set(map(abs,walsh(f)))=={d},'flat bilinear')
        need(all(sum(a!=0 for a in walsh(f[d*j:d*(j+1)]))==1 for j in range(d)),'affine rows')
        need(all(sum(a!=0 for a in walsh(f[j::d]))==1 for j in range(d)),'affine columns')
    print('bilinear equalities through 10 input bits')
    print('PASS. Integer projections, graph checks and exact coverage. Entropy comparisons are numerical diagnostics.')

if __name__=='__main__':
    all_small()
    saturation()
