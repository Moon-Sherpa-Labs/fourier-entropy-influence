"""Moment equalities and endpoint example. No pruning, raw integer transforms."""
from walklib import *

def local(f):
    return [sum(f[x]!=f[x^(1<<i)] for i in range(len(f).bit_length()-1))
            for x in range(len(f))]
tables=moments=two=0
for n in range(4):
    N=1<<n
    for f in signs(n):
        tables+=1
        s=local(f)
        w=weights(f)
        for j in (1,2):
            need(sum(z*i.bit_count()**j for i,z in enumerate(w))==N*sum(t**j for t in s))
        for d in range(max(s),n+1):
            outside=sum(z for i,z in enumerate(w) if i.bit_count() not in (d-1,d))
            rhs=sum((d-t)*(d-1-t) for t in s)*N
            need(2*outside<=rhs)
            moments+=1
            if min(s)>=d-1:
                two+=1
                need(outside==0)
                if d:le(H(w),2*(d-1)*log(2))
print('All signs through three bits',tables,'admissible caps',moments,'width at most one',two)
f=(-1,-1,-1,-1,-1,1,1,1)
need(local(f)==[0,1,1,1,2,2,2,1] and wht(f)==[-2,-2,-2,-2,-6,2,2,2])
for d in range(3,10):
    g=[z*(-1)**x.bit_count() for x in cube(d-2) for z in f]
    s=local(g)
    deg=max(i.bit_count() for i,z in enumerate(wht(g)) if z)
    need(sum(g)==0 and min(s)==d-2 and max(s)==d and deg==d+1)
    le(H(weights(g)),2*(d-1)*log(2))
print('Tolerance 4/d endpoint sign and parity lifts d=3..9, degree d+1.')
