"""Utilities. Local standard library only, one sequential computation."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'grouping'))
from common28 import *
from math import floor, log2, lgamma, acosh

def falling(n,j):
    return prod(n-i for i in range(j))

def gateword(z,m,r):
    return sum(int((z>>(r*i))%2**r==0)<<i for i in range(m))

def projection(j,z,m,b):
    # Polynomial at count z, centered indicator multiplied by b=2^r.
    return sum(comb(z,a)*comb(m-z,j-a)*(b-1)**a*(-1)**(j-a)
               for a in range(j+1))

def finite_diffs(t):
    t=list(t)
    while t:
        yield t[0]
        t=[v-u for u,v in zip(t,t[1:])]
