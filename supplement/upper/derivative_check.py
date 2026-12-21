"""Check the numerical parts of DERIVATIVES.md with standard-library integers."""
from collections import Counter
from fractions import Fraction
from math import comb
from itertools import permutations
from check import spectrum


def need(cond, label):
    if not cond:
        raise ArithmeticError(label)


def balanced_gate():
    rows = [sum(1 << (3*i+j) for j in range(3)) for i in range(3)]
    cols = [sum(1 << (3*i+j) for i in range(3)) for j in range(3)]
    diags = [sum(1 << (3*i+p[i]) for i in range(3)) for p in permutations(range(3))]
    private = [sum(1 << j for j in range(9) if j%3 != i%3 and j//3 != i//3)
               for i in range(9)]
    grid = []
    for x in range(512):
        plus = any(x & a == a for a in rows+cols)
        minus = any(x & a == 0 for a in diags)
        need(not (plus and minus), "ambiguous winner")
        if plus or minus:
            grid.append(1 if plus else -1)
        else:
            entries = [i for i,a in enumerate(private) if (x & ~(1<<i)) == a]
            need(len(entries) == 1, "private input")
            grid.append(1 << (1+entries[0]))
    need(grid.count(1) == grid.count(-1) == 247, "grid")
    truth = [z if z in [1,-1] else 1 if (y<<1)&z else -1
             for y in range(512) for z in grid]
    size = 1<<18
    need(len(truth)==size and sum(truth)==0,"balance")
    numerators = spectrum(truth)
    weights = Counter(abs(v) for v in numerators if v)
    need(sum(m*v*v for v,m in weights.items())==size*size,"Parseval")
    I = Fraction(sum(i.bit_count()*v*v for i,v in enumerate(numerators)),size*size)
    need(I == Fraction(261,128),"influence")
    # log2(v) <= bit_length(v^256)/256, for positive integer v.
    upper = sum(m*v*v*(v**256).bit_length() for v,m in weights.items())
    Hlo = 36-Fraction(2*upper,256*size*size)
    ratio = Hlo/(I-1)
    need(ratio>6 and ratio*(1-I**-4)>6,"amplification")
    print("A_0 influence",I,"entropy lower bound",Hlo)
    print("fourth-iterate ratio >",ratio*(1-I**-4),"> 6, ruling out L=2")


def amplified_tail():
    for ell in [2,3,10,100,1000]:
        r = 2
        while 4*ell*r >= 2**r:
            r += 1
        N = 2**r
        I = Fraction(N+r,N)
        m = 500
        d, k = int(ell*m*I), int(m*I)
        b = -int((-2*ell*m*I)//N)
        need(0 < b <= m and b*N >= 2*d, "data blocks")
        # Term-by-term comparison avoids factorials at very large d.
        need(k<=d and all(2*d-j >= 2*(d-j) for j in range(k)), "binomial ratio")
        if ell<=10:
            need(comb(2*d,k)>=2**k*comb(d,k), "direct binomial check")
        need(k-r*b>=m*I/2-1-r, "exponent")
        print("L",ell,"r",r,"m",m,"normalized upper estimate >= 2^",k-r*b)


if __name__=="__main__":
    balanced_gate()
    amplified_tail()
