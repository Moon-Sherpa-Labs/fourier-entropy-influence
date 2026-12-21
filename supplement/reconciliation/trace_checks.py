"""Two unrelated occurrences of 9/8. Direct integer computations. No pruning imports."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from pathlib import Path
import csv
import gzip

root=Path(__file__).resolve().parent.parent
records=root/'extremal'/'records'

def need(ok,*msg):
    if not ok:raise ArithmeticError(msg)

def chars(n):
    N=1<<n
    return [[(-1)**((x&s).bit_count()) for x in range(N)] for s in range(N)]

def transform(rows,nums):
    return [sum(x*y for x,y in zip(row,nums)) for row in rows]

def law(nums,den):
    return tuple(Q(a,den) for a in nums)

@lru_cache(None)
def entropy_power(sorted_weights):
    # Exponentiate total * entropy in bits to base two.
    t=sum(sorted_weights)
    d=1
    for w in sorted_weights:
        if w:d*=w**w
    return Q(t**t,d)

def census(n):
    N=1<<n
    M=N*N
    rows=chars(n)
    edges=[(x,y) for x,y in combinations(range(N),2) if (x^y).bit_count()==1]
    need(2*len(edges)==n*N)
    errors=verified=0
    bins={}
    for mask in range(1<<N):
        f=[1-2*(mask>>x&1) for x in range(N)]
        minor=-1 if f.count(-1)<=N//2 else 1
        k=f.count(minor)
        e=sum(f[x]==f[y]==minor for x,y in edges)
        b=sum(f[x]!=f[y] for x,y in edges)
        flips=[sum(f[x]!=f[x^(1<<i)] for x in range(N)) for i in range(n)]
        direct=Q(sum(flips),N)
        numerators=transform(rows,f)
        weights=[v*v for v in numerators]
        need(sum(weights)==M and n*k==2*e+b and 2*b==sum(flips),n,mask)
        degree=sum(s.bit_count()*v for s,v in enumerate(weights))
        need(degree==2*N*b and direct==Q(degree,M),n,mask)
        for j,c in enumerate(flips):
            need(sum(w for s,w in enumerate(weights) if s>>j&1)==c*N,n,mask,j)
        bad=Q(e+2*b,N)
        need(bad-direct==Q(e,N) and (bad==direct)==(e==0))
        errors+=bad!=direct
        # Kernel evaluated by dot products at signed vectors (1, sqrt(3) f) / 2.
        # Twice K equals 2 or -1. Angle in units of pi/3 is respectively 0 or 2.
        kernel=lambda x,y:(1+3*f[x]*f[y])//2
        steps=sum({2:0,-1:2}[kernel(x,x^(1<<j))] for j in range(n) for x in range(N))
        J=Q(steps,3*N)
        need(J==Q(2,3)*direct,n,mask)
        # Fold the complete ordered-pair kernel by the displacement x xor y.
        # Unnormalized q1 and q3 use denominators 4M and 16M respectively.
        matches=[sum(f[x]==f[x^z] for x in range(N)) for z in range(N)]
        r1=transform(rows,[4*m-2*(N-m) for m in matches])
        r3=transform(rows,[16*m-2*(N-m) for m in matches])
        need(r1==[3*w+M*(s==0) for s,w in enumerate(weights)],n,mask)
        need(r3==[9*w+7*M*(s==0) for s,w in enumerate(weights)],n,mask)
        need(sum(s.bit_count()*w for s,w in enumerate(r1))==3*degree)
        # Orthogonal binary partition law from the equality kernel.
        partition=transform(rows,matches)
        need([2*w for w in partition]==[w+M*(s==0) for s,w in enumerate(weights)])
        need(2*sum(s.bit_count()*w for s,w in enumerate(partition))==degree)
        if k:
            need(J>0 and Q(3,4)*direct/J==Q(9,8))
            # Uses the entire law, including any mass already present at zero.
            need(entropy_power(tuple(sorted(r1)))>entropy_power(tuple(sorted(weights)))**3)
            verified+=1
        else:
            need(J==direct==0 and r1[0]==4*M and r3[0]==16*M)
        if n==3:
            action='constant' if k==0 else ('keep' if mask in kept else 'discard')
            bins.setdefault((k,e,b,action),[]).append(mask)
            if k==2 and e==1:
                need(action=='keep' and direct==1 and bad==Q(9,8) and J==Q(2,3))
                need(degree==64 and sorted(flips)==[0,4,4])
                need(sorted(weights)==[0]*4+[16]*4)
                if mask==3:
                    need(numerators==[4,0,-4,0,-4,0,-4,0])
                    need(law(r1,4*M)==(Q(7,16),0,Q(3,16),0,Q(3,16),0,Q(3,16),0))
                    need(law(r3,16*M)==(Q(37,64),0,Q(9,64),0,Q(9,64),0,Q(9,64),0))
                    print('Q3 A={000,001}: k e b',k,e,b,'flip counts',flips,'Walsh numerators',numerators)
                    print('I',direct,'wrong I',bad,'I(partition)',Q(degree,2*M),'I1',Q(3*degree,4*M),'J',J)
                    print('angular multiplier',(Q(3,4)*direct)/J,'with incorrect J it would be',Q(3,4)*direct/(Q(2,3)*bad))
        if n==2 and mask==1:
            need(e==0 and direct==bad==1 and J==Q(2,3) and len(set(weights))==1)
            print('Q2 point: no internal edge, I',direct,'angular multiplier',Q(3,4)*direct/J)
    print('n',n,'tables',1<<N,'bad-edge errors',errors,'strict entropy and angular tests',verified)
    need(verified==(1<<N)-2)
    return bins

def saved(bins):
    with (records/'observed.csv').open() as f:
        old={(int(r['minority_size']),int(r['internal']),int(r['boundary']),r['decision']):
             (int(r['sign_count']),int(r['first_truth_mask'],16),int(r['last_truth_mask'],16))
             for r in csv.DictReader(f) if int(r['n'])==3}
    need(old=={z:(len(ms),min(ms),max(ms)) for z,ms in bins.items()})
    raw=gzip.decompress((records/'direct-3.txt.gz').read_bytes())
    need(raw==gzip.decompress((root/'extremal'/'strengthened'/'direct-3.txt.gz').read_bytes()))
    direct={}
    for line in raw.decode().splitlines():
        if line.startswith('bucket '):
            k,b,size,first,last,score=map(int,line.split()[1:])
            direct[k,b]=size,first,last
    need(direct=={(k,b):v for (k,e,b,a),v in old.items()} and len(old)==len(direct))
    need(len(kept)==40 and old[2,1,4,'keep']==(24,3,252))
    need(sum(w[0] for z,w in old.items() if z[3]=='discard')==214)
    print('Q3 checked against both direct streams, observed bins and minority masks:',len(bins),'bins')
    print('Q3 kept 40 including 24 adjacent-pair signs, discarded 214, constants 2. All 256 checked.')

if __name__=='__main__':
    blob=gzip.decompress((records/'kept-3.bin.gz').read_bytes())
    need(len(blob)==len(set(blob))==20)
    kept=set(blob)|{255^m for m in blob}
    for n in range(5):
        bins=census(n)
        if n==3:saved(bins)
    print('PASS. Direct enumeration. Both occurrences of 9/8 separated by exact arithmetic.')
