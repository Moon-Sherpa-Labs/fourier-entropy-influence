"""Diagnostic cross-checks. Requires NumPy. No part of the lower bound relies on floats."""
from decimal import Decimal, localcontext
from random import Random
import numpy as np
from verify import (CORNERS, HIGH, LOW, MASKS, ONE, P, Q, TARGET, T, ZERO,
                    Gate, ar, certify, combine, h_series, need, rat, setup, trial)


def mid(x):
    return (x.lo + x.hi) / (2 * ar.SCALE)


def approx(x,y):
    need(abs(x-y) < 1e-11, f'{x} != {y}')


def compare_logs():
    rng = Random(473)
    with localcontext() as c:
        c.prec = 100
        for n in range(1, 501):
            m = rng.randrange(1, 2**n)
            box = ar.log_point(m)
            true = (Decimal(m).ln()/Decimal(2).ln()-ar.BITS)*ar.SCALE
            need(box.lo <= true <= box.hi, 'log regression')


def literal_functions():
    # Direct 18-bit tables built by testing the six rows/columns, all six
    # permutations of a transversal, and the four positive corners of a gap.
    from itertools import permutations
    nums = np.arange(2**18)
    grid = ((nums[:,None] >> np.arange(9)) & 1).reshape(-1,3,3)
    plus = ((grid.sum(1)==3) | (grid.sum(2)==3)).any(1)
    minus = np.zeros(len(nums),bool)
    for pi in permutations(range(3)):
        minus |= grid[:,range(3),pi].sum(1)==0
    targets = [np.where(plus,1.,np.where(minus,-1.,0.)) for _ in range(2)]
    for j in P:
        r,k = divmod(j,3)
        ok = (~plus & ~minus)
        for i in range(3):
            for l in range(3):
                if i != r and l != k:
                    ok &= grid[:,i,l]==1
        z = (nums[ok] >> (j+9)) & 1
        x = grid[ok,r,k]
        targets[0][ok] = 2*z-1
        gate = (x | z) if j in CORNERS else (x & z)
        targets[1][ok] = 2*gate-1
    need(all(np.all(abs(t)==1) for t in targets),'missing gap')
    return targets


def direct(f,means):
    # Orthonormal transform in the biased basis, directly on the full table.
    coeff = f.copy()
    influence = 0.
    for j,b in enumerate(means):
        q = (1+b)/2
        a, d = coeff[::2], coeff[1::2]
        coeff = np.concatenate([(1-q)*a+q*d, np.sqrt(q*(1-q))*(d-a)])
        # A separate spatial calculation of pivotal probabilities.
        loss = (f != f[np.arange(f.size) ^ (1<<j)]).astype(float)
        for u in means:
            loss = loss[::2]*((1-u)/2)+loss[1::2]*((1+u)/2)
        influence += (1-b*b)*loss[0]
    mass = coeff**2
    H = -(mass[mass>0]*np.log2(mass[mass>0])).sum()
    approx(mass.sum(),1)
    approx(influence,sum(x*mask.bit_count() for mask,x in enumerate(mass)))
    z = coeff[0]
    v = 1-z*z
    cost = (0 if z==0 else -z*z*np.log2(z*z))-v*np.log2(v)
    return z,H-cost-mid(TARGET)*(influence-v),influence,H


def test_cases():
    ar.set_domain(LOW.hull(HIGH))
    f0,f1 = literal_functions()
    data = direct(f0,[0.]*18)
    start,_ = setup(TARGET,1)
    approx(data[0],0)
    approx(data[2],261/128)
    approx(data[1],mid(start.score.val()))
    print('18-bit gate, I and H/(I-1)',data[2],data[3]/(data[2]-1))
    means = [rat(str(t)+'/16') for t in [-4,1,-3,2,3,-2,-1,4,0]]
    inputs = [Gate(T(t)) for t in means]
    private = []
    for j,t in enumerate(means):
        direction = 1 if j in CORNERS else -1
        z = (t + direction)/2
        prob = (1-direction*t)/2
        var, vb = 1-z*z, 1-t*t
        def entropy(p):
            return -p*ar.lg(p)
        # Fourier masses of a two-input AND or OR at (t,0).
        value = entropy(vb/4)*2+entropy(prob*prob)-entropy(var)
        value -= TARGET*(vb/2 + prob - var)
        private.append(Gate(T(z),ZERO,T(value),T(ONE/2)))
    joined = combine(inputs,private,TARGET,P,uniform_origin=False)
    z,s,_,_ = direct(f1,[mid(t) for t in means]+[0.]*9)
    approx(mid(joined.mean.val()),z)
    approx(mid(joined.score.val()),s)
    print('18-bit mixed AND/OR gate, biased mean and score',z,s)


def negative_controls():
    # Deliberately invalid bound and invalid transition.
    try:
        certify(trial(LOW.hull(HIGH),rat("6.5218511677"),False))
    except ArithmeticError as e:
        need(str(e) in ('nonpositive score','round score'),'unexpected failure')
        print('larger target rejected by this certificate')
    else:
        raise RuntimeError('negative control passed')
    try:
        certify(([(ONE, ONE, ar.SCALE)]*2, ONE))
    except ArithmeticError as e:
        need(str(e)=='invariance','unexpected failure')
        print('bad transition rejected')
    else:
        raise RuntimeError('negative control passed')


if __name__=='__main__':
    compare_logs()
    print('500 logarithm checks passed')
    test_cases()
    negative_controls()
