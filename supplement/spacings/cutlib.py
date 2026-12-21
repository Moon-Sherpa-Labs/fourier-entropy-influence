"""Finite mask, report and hidden count laws. Inputs have integer weights."""
from common27 import *

def cuts(w,a):
    n=len(w).bit_length()-1
    full=(1<<n)-1
    pf=polar(w)
    for P in range(1<<n):
        J=full^P
        prob=a**P.bit_count()*(1-a)**J.bit_count()
        table={}
        for T in subsets(J):
            exact=Counter()
            cover=Counter()
            for b,v in pf.items():
                if T&b!=T:continue
                z=(b&P).bit_count()
                cover[z]+=v
                if b&J==T:exact[z]+=v
            table[T]=(exact,cover)
        yield P,prob,table

def observe(w,a):
    agg=defaultdict(Fr)
    norm=sum(w)
    for P,prob,table in cuts(w,a):
        for T,(h,v) in table.items():
            for k,x in h.items():
                agg[tuple(sorted(v.items())),k]+=prob*x/norm
    need(sum(agg.values())==1)
    return [(float(pr),dict(v),k) for (v,k),pr in agg.items()]
