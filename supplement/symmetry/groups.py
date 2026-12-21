"""Finite projective-line checks. These routines use only small binary fields."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'transport'))
from flow import *
from collections import Counter

def group(d):
    q=1<<d
    poly=[None,3,7,11,19,37,67][d]
    def mul(x,y):
        z=0
        while y:
            if y&1:z^=x
            y>>=1
            x<<=1
            if x&q:x^=poly
        return z
    table=[[mul(i,j) for j in range(q)] for i in range(q)]
    for i in range(1,q):need(len(set(table[i]))==q)
    inv=[q]+[table[i].index(1) for i in range(1,q)]+[0]
    N=q+1
    linear=[tuple(y^b for y in table[a])+(q,) for a in range(1,q) for b in range(q)]
    ans=linear.copy()
    for perm in linear:
        for c in range(q):
            ans.append(tuple(perm[inv[x^c]] for x in range(q))+(perm[0],))
    need(len(ans)==N*(N-1)*(N-2) and len(set(p[:3] for p in ans))==len(ans))
    return ans

def transform(x,perm):
    return sum(((x>>i)&1)<<j for j,i in enumerate(perm))

def winner(x,images,k,n,m,seed_sign=1):
    # Lexicographic rank is encoded from the high bit to the low bit.
    N=len(images[0])
    val=-1
    tied=False
    for perm in images:
        w=0
        for t in range(k):w=2*w+((x>>perm[t])&1)
        comp=(1<<k)-1-w
        code=max(w,comp)
        if code>val:
            val=code
            pick=perm
            pos=w>comp
            tied=False
        elif code==val:
            tied=True
    if tied:return (1 if 2*x.bit_count()>N else -1),True
    z=1 if pos else -1
    for j in range(m):
        if all(((x>>pick[k+j*n+i])&1)==int(pos) for i in range(n)):
            z*=-1
    return z*seed_sign**m,False
