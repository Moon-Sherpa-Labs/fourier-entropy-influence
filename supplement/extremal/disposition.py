"""Decision ledger and lossless minority-set representation. Python standard library."""
import csv
import gzip
import hashlib
import json
import struct
import sys
from math import comb
from pathlib import Path
from screen import need, maxedges, family, entropy_test, powers

ROOT=Path(__file__).resolve().parent

def P(k):
    return sum(x.bit_count() for x in range(k))

def stats(n,mask):
    N=1<<n
    if mask<0 or mask>=(1<<N):raise ValueError('truth table does not fit')
    k=mask.bit_count()
    if 2*k>N:
        k=N-k
        mask^=(1<<N)-1
    internal=0
    for bit in range(n):
        shift=1<<bit
        bottom=sum(1<<x for x in range(N) if not (x&shift))
        internal+=(mask & (mask>>shift) & bottom).bit_count()
    return k,internal

def decide(n,mask):
    if n<0 or n>6:raise ValueError('recorded dimensions are 0 through 6')
    k,e=stats(n,mask)
    if k==0:return {'n':n,'mask':hex(mask),'class':'constant'}
    r=P(k)-e
    cmp=entropy_test(n,k,r)
    return dict(n=n,mask=hex(mask),minority=k,internal=e,deficit=r,
                bound_vs_point=cmp,decision='discarded' if cmp<0 else 'kept')

def save_masklist(path,n,masks):
    # Sorted minority masks, including both members of any equal-size pair.
    width=max(1,(1<<n)//8)
    blob=b''.join(x.to_bytes(width,'little') for x in masks)
    path.write_bytes(gzip.compress(blob,compresslevel=6,mtime=0))
    return hashlib.sha256(blob).hexdigest()

def load_masklist(path,n):
    fmt={0:'B',1:'B',2:'B',3:'B',4:'H',5:'I',6:'Q'}[n]
    raw=gzip.decompress(path.read_bytes())
    return [x[0] for x in struct.iter_unpack('<'+fmt,raw)]

def write_ledger(dest):
    dest.mkdir(parents=True,exist_ok=True)
    index=[]
    with (dest/'classes.csv').open('x',newline='') as file:
        out=csv.writer(file,lineterminator='\n')
        out.writerow(('n','k','max_internal','min_internal_kept','max_internal_discarded',
                      'last_kept_comparison','first_discarded_comparison','kept_minority_masks',
                      'kept_signs','discarded_signs','total_nonconstant_signs_at_k'))
        for n in range(7):
            N=1<<n
            for k in range(N+1):
                need(maxedges(n,k)==P(k),'sharp edge recurrence')
            masks=[]
            kept=discarded=0
            ties=0
            for k in range(1,N//2+1):
                maximum=P(k)
                r=0
                while r<=maximum and entropy_test(n,k,r)>=0:
                    r+=1
                min_e=maximum-r+1
                # Closed ranges. min_e=maximum+1 is empty, min_e=0 discards none.
                at_end=entropy_test(n,k,r-1) if r else ''
                after=entropy_test(n,k,r) if r<=maximum else ''
                if r: need(at_end>=0,'last kept')
                if after!='':need(after<0,'discarded endpoint')
                before=len(masks)
                for j in range(r):masks.extend(family(n,k,j))
                num=len(masks)-before
                copies=1 if k*2==N else 2
                nt=comb(N,k)*copies
                need(0<=num<=comb(N,k),'mask count')
                nk=num*copies
                kept+=nk
                discarded+=nt-nk
                if k*2==N:ties+=num
                out.writerow((n,k,maximum,min_e,min_e-1,at_end,after,num,nk,nt-nk,nt))
            masks.sort()
            need(all(masks[i]<masks[i+1] for i in range(len(masks)-1)),'duplicate')
            need(kept==2*len(masks)-ties and kept+discarded+2==1<<N,'total count')
            file.flush()
            fn=f'kept-{n}.bin.gz'
            digest=save_masklist(dest/fn,n,masks)
            index.append(dict(n=n,filespec=fn,sha256_uncompressed=digest,minority_masks=len(masks),
                              kept_signs=kept,discarded_signs=discarded,constants=2,total=1<<N))
            print(n,len(masks),'minority masks',kept,'kept signs',discarded,'discarded signs',flush=True)
            family.cache_clear()
    (dest/'index.json').write_text(json.dumps(index,indent=2)+'\n')

if __name__=='__main__':
    if len(sys.argv)==3 and sys.argv[1]=='build':
        write_ledger(Path(sys.argv[2]))
    elif len(sys.argv)==4 and sys.argv[1]=='inspect':
        print(json.dumps(decide(int(sys.argv[2]),int(sys.argv[3],0))))
    else:
        raise SystemExit('build NEW_DIRECTORY   or   inspect DIMENSION TRUTH_MASK')
