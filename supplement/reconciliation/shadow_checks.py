"""Replay a deliberately invalid denominator for comparison only.
No sign is screened out of the direct enumeration. No search routine is imported.
"""
import csv
import gzip
import hashlib
import io
import json
import struct
import sys
from collections import Counter
from functools import lru_cache
from math import gcd
from pathlib import Path
from trace_checks import need,records,entropy_power

here=Path(__file__).resolve().parent

@lru_cache(None)
def comparison(n,k,e,error):
    N=1<<n
    total=N*N
    mass=4*k*(N-k)
    energy=N*(2*(n*k-2*e)+(e if error else 0))
    base=2*N*n
    need(0<energy<=n*mass)
    # Log of left product is N^2 times the historical cap U.
    # Compare U/I to H(point)/I(point), after clearing both denominators.
    # Cancel common exponents per base before integer powers.
    terms=Counter()
    def term(a,z):
        if a:terms[a]+=a*z
    for a in (total,n*mass):term(a,base)
    for a in (mass,total-mass,energy,n*mass-energy):term(a,-base)
    term(total,-energy)
    term((N-2)**2,energy)
    term(4,(N-1)*energy)
    g=gcd(*terms.values())
    if not g:return 0
    lo=hi=1
    for a,z in terms.items():
        if z>0:lo*=a**(z//g)
        if z<0:hi*=a**(-z//g)
    return (lo>hi)-(lo<hi)

def check_pair():
    point=entropy_power((36,)+(4,)*7)
    U=entropy_power((16,48))
    real=U*entropy_power((64,80))
    fake=U*entropy_power((72,72))
    need(real**3>point**4 and fake**2<point**3)
    need(comparison(3,2,1,False)==1 and comparison(3,2,1,True)==-1)

def bins(n,raw,details):
    N=1<<n
    seen=Counter()
    if n<=4:
        # Measure the undirected input graph, with no assumptions on the size or cut.
        edges=[(x,x^(1<<i)) for x in range(N) for i in range(n) if not (x>>i&1)]
        restored={a for m in raw for a in (m,m^((1<<N)-1))}
        for mask in range(1<<N):
            m=mask if 2*mask.bit_count()<=N else mask^((1<<N)-1)
            k=m.bit_count()
            e=sum((m>>x)&(m>>y)&1 for x,y in edges)
            b=sum(((m>>x)^(m>>y))&1 for x,y in edges)
            need(b==n*k-2*e)
            action='constant'
            bad='constant'
            if k:
                action='keep' if comparison(n,k,e,False)>=0 else 'discard'
                bad='keep' if comparison(n,k,e,True)>=0 else 'discard'
                need((mask in restored)==(action=='keep'))
                need(action!='discard' or bad=='discard')
                if n==3:need((action!=bad)==(k==2 and e==1))
                if action=='keep':seen[k,e]+=1
            if n==3:details.writerow([hex(mask),k,e,b,2*b,e+2*b,action,bad])
        return seen
    starts=[sum(1<<x for x in range(N) if not (x&1<<i)) for i in range(n)]
    last=-1
    for mask in raw:
        need(mask>last)
        last=mask
        k=mask.bit_count()
        need(0<k<=N//2)
        # Count each undirected internal edge once by its lower endpoint.
        e=sum((mask&(mask>>(1<<i))&s).bit_count() for i,s in enumerate(starts))
        seen[k,e]+=2 if 2*k<N else 1
    return seen

def save_or_check(name,text):
    path=here/name
    if sys.argv[1:]==['--initialize']:
        with path.open('x') as f:f.write(text)
    else:
        need(path.read_bytes()==text.encode(),name)

def run():
    check_pair()
    masklist=io.StringIO()
    details=csv.writer(masklist,lineterminator='\n')
    details.writerow(['truth_mask','k','e','boundary','correct_NI','incorrect_NI','recorded','hypothetical'])
    ledger=io.StringIO()
    table=csv.writer(ledger,lineterminator='\n')
    table.writerow(['n','k','e','boundary','recorded_kept_signs','correct_comparison','incorrect_comparison','hypothetically_lost'])
    for data in json.loads((records/'index.json').read_text()):
        n=data['n']
        raw=gzip.decompress((records/data['filespec']).read_bytes())
        need(hashlib.sha256(raw).hexdigest()==data['sha256_uncompressed'])
        masks=(m for m, in struct.iter_unpack('<'+('B','B','B','B','H','I','Q')[n],raw))
        seen=bins(n,masks,details)
        need(sum(seen.values())==data['kept_signs'])
        if n<=5:
            with (records/'observed.csv').open() as f:
                previous={(int(r['minority_size']),int(r['internal'])):int(r['sign_count'])
                          for r in csv.DictReader(f) if int(r['n'])==n and r['decision']=='keep'}
            need(seen==previous)
        changed=0
        for (k,e),num in sorted(seen.items()):
            left=comparison(n,k,e,False)
            right=comparison(n,k,e,True)
            need(left>=0 and right<=left)
            lost=num if right<0 else 0
            changed+=lost
            table.writerow([n,k,e,n*k-2*e,num,left,right,lost])
        print(n,'direct all tables' if n<=4 else 'saved retained masks and complements',
              'kept',sum(seen.values()),'hypothetically lost',changed,'remaining',sum(seen.values())-changed)
    save_or_check('three-bit.csv',masklist.getvalue())
    save_or_check('shadow.csv',ledger.getvalue())
    print('PASS. Counterfactual only. No altered search decisions or large fresh sweep.')

if __name__=='__main__':run()
