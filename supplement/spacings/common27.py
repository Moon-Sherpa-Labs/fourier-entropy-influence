"""Finite checks in nats. Use int or Fraction for discrete probability calculations."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'sampling'))
from common import *
from math import factorial, exp, e
from itertools import permutations
from functools import lru_cache

def laws():
    for n in range(4):
        for f in signs(n):
            yield 'sign',weights(f),f
    rng=Random(27011)
    for n in range(1,5):
        for j in range(12):
            f=tuple(rng.choice((-1,1)) for _ in cube(n))
            if n==4:yield 'larger',weights(f),f
            v=[rng.randrange(10) if rng.random()<.5 else 0 for _ in cube(n)]
            if sum(v):yield 'other',v,None

def par(x):
    return -1 if x.bit_count()%2 else 1

def polar(w):
    return {s:t for s,t in enumerate(w) if t}
