"""Audit every pruning decision independently of the integer-power screen."""
from pathlib import Path
from collections import Counter
from functools import lru_cache
from fractions import Fraction as Q
from math import comb,log2
import csv
import gzip
import hashlib
import json
import sys
import numpy as np
from disposition import load_masklist,stats
from skew_checks import need,walsh

ROOT=Path(__file__).resolve().parent
SCALE=1<<48

def log_series(x):
    # ln x for 1<=x<=2 by the positive atanh series.
    z=(x-1)/(x+1)
    need(0<=z<=Q(1,3),'series bound')
    t=z
    low=Q(0)
    for d in range(1,50,2):
        low+=2*t/d
        t*=z*z
    return low,low+2*t/(51*(1-z*z))

LN2=log_series(Q(2))

@lru_cache(None)
def log_box(a):
    if a==0:return (0,0)  # zero terms are never evaluated as logs
    b=a.bit_length()-1
    l,h=log_series(Q(a,1<<b))
    return (b*SCALE+int(l*SCALE//LN2[1]),b*SCALE-int((-h*SCALE)//LN2[0]))

def exact_sign(terms):
    # Outward log intervals first. Resolve any possible tie by prime exponents.
    lower=upper=0
    for a,t in terms:
        if not t:continue
        need(a>0,'logarithm domain')
        lo,hi=log_box(a)
        lower+=t*(lo if t>=0 else hi)
        upper+=t*(hi if t>=0 else lo)
    if lower>0:return 1
    if upper<0:return -1
    c=Counter()
    for a,t in terms:
        if t==0:continue
        i=2
        while a>1 and i*i<=a:
            while a%i==0:
                c[i]+=t
                a//=i
            i+=1
        if a>1:c[a]+=t
    need(not any(c.values()),('unresolved nonzero exponent',terms))
    return 0

def point_terms(N):
    z=(N-2)**2
    return [(N*N,N*N),(z,-z),(4,-4*(N-1))]

def compare_cap(n,k,e):
    # V=N^2 epsilon. E=N^2 I. Log terms obtained by expanding the
    # two independent-bit pieces directly without entropy_test().
    N=1<<n
    U=(N-2*k)**2
    V=N*N-U
    E=2*N*(n*k-2*e)
    F=n*V-E
    need(0<E<=V*n and V>0,'edge and variance range')
    terms=[(N*N,N*N),(U,-U),(V,-V),(n*V,n*V),(E,-E),(F,-F)]
    return exact_sign([(a,t*2*N*n) for a,t in terms]+[(a,-t*E) for a,t in point_terms(N)])

def exact_table(n,m):
    N=1<<n
    A=walsh(1-2*((m>>x)&1) for x in range(N))
    E=sum(s.bit_count()*v*v for s,v in enumerate(A))
    k,e=stats(n,m)
    need(E==2*N*(n*k-2*e) and E>0,'Walsh vs edge')
    terms=[(N*N,N*N)]+[(a*a,-a*a) for a in A if a]
    return exact_sign([(a,t*2*N*n) for a,t in terms]+[(a,-t*E) for a,t in point_terms(N)])

def check_classes(rows):
    pairs=ties=0
    for (n,k),row in rows.items():
        start=row['min_internal_kept']
        top=sum(bin(v).count('1') for v in range(k))
        need(top==row['max_internal'] and 0<=start<=top+1,'internal range')
        need(row['max_internal_discarded']==start-1,'complementary ranges')
        for e in range(top+1):
            cmp=compare_cap(n,k,e)
            pairs+=1
            ties+=int(cmp==0)
            need((cmp>=0)==(e>=start),('screen decision',n,k,e,cmp))
            if e==start:need(cmp==row['last_kept_comparison'],'tie retention')
            if e==start-1:need(cmp==row['first_discarded_comparison'],'fail endpoint')
        N=1<<n
        need(row['total_nonconstant_signs_at_k']==comb(N,k)*(1 if 2*k==N else 2),'volume')
        need(row['kept_signs']+row['discarded_signs']==row['total_nonconstant_signs_at_k'],'volume split')
    print('independently checked (n,k,e) bins',pairs,'exact ties retained',ties,flush=True)

def check_direct(root,n,rows,kept,observations):
    N=1<<n
    bins={}
    near=set()
    seen=[]
    with gzip.open(root/f'direct-{n}.txt.gz','rt') as stream:
        for line in stream:
            kind,*nums=line.split()
            z=list(map(int,nums))
            if kind=='end':end=z
            elif kind=='potential':
                need(z[0] not in near,'no duplicate close table')
                near.add(z[0])
            elif kind=='edge':seen.append(z[0])
            elif kind=='bucket':
                k,b,count,first,last,score=z
                need((k,b) not in bins and (n*k-b)%2==0,'raw bucket')
                e=(n*k-b)//2
                bins[k,b]=count
                for m in (first,last):need(stats(n,m)==(k,e),('bucket witnesses',n,m))
                action='constant' if k==0 else ('keep' if e>=rows[n,k]['min_internal_kept'] else 'discard')
                observations.writerow([n,k,e,b,action,count,hex(first),hex(last),score])
            else:raise ValueError('unknown audit stream tag')
    need(end==[n,1<<N,len(near),len(seen)],('end count',end))
    need(sum(bins.values())==1<<N and bins[0,0]==2,'all signs')
    accepted=[]
    for m in seen:
        k,e=stats(n,m)
        need(k==m.bit_count() and rows[n,k]['max_internal']-e<=1,'direct audit mask')
        if e>=rows[n,k]['min_internal_kept']:accepted.append(m)
    if accepted!=kept:
        (root/f'discrepancy-{n}.txt').write_text(str(sorted(set(accepted)^set(kept)))+'\n')
        raise ValueError('direct mask discrepancy')
    for k in range(1,N//2+1):
        row=rows[n,k]
        need(row['max_internal']-row['min_internal_kept']<=1,'recorded edge band adequate')
        direct=Counter()
        for (j,b),cnt in bins.items():
            if j==k:
                e=(n*k-b)//2
                direct[e>=row['min_internal_kept']]+=cnt
        need(direct[True]==row['kept_signs'] and direct[False]==row['discarded_signs'],'all discarded counts')
    results={m:exact_table(n,m) for m in near}
    need(all(cmp<=0 for cmp in results.values()),('improvement',n,results))
    return sorted(m for m,cmp in results.items() if cmp==0),len(near)

def check_six(root,rows):
    small={}; candidates=[]; possible=[]; paired={}
    for line in (root/'six-cross.txt').read_text().splitlines():
        words=line.split()
        if words[0]=='direct-small':
            k,total,potential,score=map(int,words[1:])
            small[k]=total
            need(total==comb(64,k),'direct binomial')
        if words[0]=='direct-close':candidates.append(int(words[1]))
        if words[0]=='possible':possible.append(int(words[1]))
        if words[0]=='matched-bin':
            k,total,_=map(int,words[1:])
            paired[k]=total
    need(set(small)==set(range(1,7)),'six sample sizes')
    for k in range(1,33):
        need(paired.get(k,0)==rows[6,k]['kept_minority_masks'],'six paired counts')
    need(sorted(m for m in possible if m.bit_count()<=6)==candidates,'direct low-size near set')
    need(all(exact_table(6,m)==0 for m in possible),'six exact equality')
    print('n=6 unpruned minority sets of sizes 1..6',sum(small.values()),'close',len(candidates),flush=True)
    return sorted(possible)

def retained(n,kept,rows):
    # Fresh Walsh computation. Independent 48-bit log enclosures from power series.
    N=1<<n
    table=[]
    for j in range(N+1):
        if j==0:table.append(0);continue
        # Use a lower bound on 2^16 j^2 log2(N^2/j^2) divided by j^2 first.
        L=(2*n*SCALE-log_box(j*j)[1])//(1<<32)
        need((L+1)*(1<<32)>=2*n*SCALE-log_box(j*j)[0],'outward price error')
        table.append(j*j*L)
    price=np.array(table,dtype=np.int64)
    threshold=table[N-2]+(N-1)*table[2]
    labels=np.arange(N,dtype=np.uint64)
    bits=np.array([s.bit_count() for s in range(N)],dtype=np.int64)
    cuts=np.array([0]+[rows[n,k]['min_internal_kept'] for k in range(1,N//2+1)])
    close=[];hist=np.zeros(N//2+1,dtype=np.int64)
    for i in range(0,len(kept),8192):
        m=np.array(kept[i:i+8192],dtype=np.uint64)
        a=1-2*((m[:,None]>>labels[None,:])&1).astype(np.int16)
        k=(N-a.sum(axis=1))//2
        hist+=np.bincount(k,minlength=N//2+1)
        for step in range(n):
            v=a.reshape(len(m),-1,2,1<<step)
            l=v[:,:,0,:].copy()
            r=v[:,:,1,:].copy()
            v[:,:,0,:]=l+r
            v[:,:,1,:]=l-r
        w=a.astype(np.int64)**2
        energy=(w*bits[None,:]).sum(axis=1)
        need(np.all(w.sum(axis=1)==N*N),'retained normalization')
        need(np.all(energy%(2*N)==0),'integral boundary')
        B=energy//(2*N)
        need(np.all((n*k-B)%2==0) and np.all((n*k-B)//2>=cuts[k]),'retained disposition')
        scores=price[np.abs(a)].sum(axis=1)
        close.extend(map(int,m[(scores+N*N)*(2*N*n)>=threshold*energy]))
    need(list(hist)==[0]+[rows[n,k]['kept_minority_masks'] for k in range(1,N//2+1)],'coverage by volume')
    results={m:exact_table(n,m) for m in close}
    need(all(cmp<=0 for cmp in results.values()),'survivor better than benchmark')
    return sorted(m for m,cmp in results.items() if cmp==0)

def audit(root):
    with (root/'classes.csv').open() as stream:
        rows={(int(row['n']),int(row['k'])):{s:(int(x) if x else None) for s,x in row.items()}
              for row in csv.DictReader(stream)}
    need(set(rows)=={(n,k) for n in range(1,7) for k in range(1,2**(n-1)+1)},'all classes')
    check_classes(rows)
    index=json.loads((root/'index.json').read_text())
    need([row['n'] for row in index]==list(range(7)),'all dimensions')
    winners={}
    with (root/'observed.csv').open('w',newline='') as out:
        writer=csv.writer(out,lineterminator='\n')
        writer.writerow(['n','minority_size','internal','boundary','decision','sign_count','first_truth_mask','last_truth_mask','max_scaled_entropy_lower'])
        for n,row in enumerate(index):
            N=1<<n
            blob=gzip.decompress((root/row['filespec']).read_bytes())
            need(hashlib.sha256(blob).hexdigest()==row['sha256_uncompressed'],'mask digest')
            kept=load_masklist(root/row['filespec'],n)
            need(len(kept)==row['minority_masks'] and all(x<y for x,y in zip(kept,kept[1:])),'mask records')
            need(row['kept_signs']==sum(r['kept_signs'] for (d,k),r in rows.items() if d==n),'kept volume')
            need(row['discarded_signs']==sum(r['discarded_signs'] for (d,k),r in rows.items() if d==n),'discarded volume')
            need(row['kept_signs']+row['discarded_signs']+2==1<<N,'all tables')
            if n<=5:
                ties,near=check_direct(root,n,rows,kept,writer)
                print('full direct',n,'all',1<<N,'interval candidates',near,'kept masks agree',len(kept),flush=True)
            else:ties=check_six(root,rows)
            if n==0:continue
            best=retained(n,kept,rows)
            allsigns=sorted(set(best)|{m^((1<<N)-1) for m in best})
            need((allsigns if n<=5 else best)==ties,'two methods of scoring')
            expected=sorted({1<<s for s in range(N)}|{((1<<N)-1)^(1<<s) for s in range(N)})
            need(allsigns==expected,('other winners',n))
            winners[n]=[hex(m) for m in allsigns]
            q=4*(N-1)/(N*N)
            h=-(1-q)*log2(1-q) if q<1 else 0.
            h+=q*(2*n-2)
            print('n',n,'benchmark ties',len(allsigns),'H/I diagnostic',round(h*N/(2*n),10),flush=True)
    (root/'point-ties.json').write_text(json.dumps(winners,indent=2)+'\n')
    print('PASS. No discrepancies in kept versus discarded sets or maximizers in the checked ranges.')

if __name__=='__main__':
    audit(Path(sys.argv[1]) if len(sys.argv)==2 else ROOT/'records')
