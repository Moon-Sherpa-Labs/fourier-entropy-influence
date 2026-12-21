"""Exact small-cube tests of the count inequality and the paired degrees.
Python standard library only. No floating-point computations.
"""
from itertools import product
from random import Random


def spectrum(values):
    step = 1
    a = list(values)
    while step < len(a):
        for base in range(0, len(a), 2*step):
            for i in range(base, base+step):
                u, v = a[i], a[i+step]
                a[i], a[i+step] = u+v, u-v
        step *= 2
    return a


def pattern(values):
    n = len(values).bit_length()-1
    return tuple(n - ((u & -u).bit_length()-1) if u else -1 for u in spectrum(values))


def affine_cells(n):
    # Generate all linear spaces by increasing span, then all their cosets.
    full = range(1 << n)
    seen = {frozenset({0})}
    todo = list(seen)
    while todo:
        space = todo.pop()
        for a in full:
            if a in space:
                continue
            larger = space | frozenset(a ^ b for b in space)
            if larger not in seen:
                seen.add(larger)
                todo.append(larger)
    for space in seen:
        codim = n+1-len(space).bit_length()
        left = set(full)
        while left:
            a = min(left)
            cell = tuple(sorted(a ^ b for b in space))
            yield codim, cell
            left.difference_update(cell)


def check(ds, codim, cell):
    items = [(i.bit_count(), ds[i]) for i in cell if ds[i] >= 0]
    degree = sorted((s for s,d in items),reverse=True)
    prec = sorted((d for s,d in items),reverse=True)
    slack = 0
    for s,d in zip(degree,prec):
        slack += 2*s - d - 1 + codim
        if slack < 0:
            raise AssertionError(('partial sum',ds,codim,cell,items))
    for j in range(1,max(prec,default=0)+1):
        vals = sorted(s for s,d in items if d>=j)
        if not all(a+b >= j+1-codim for a,b in zip(vals,reversed(vals))):
            raise AssertionError(('pairing',ds,codim,cell,items,j))


def small():
    for n, expected in enumerate([3,11,51,307],1):
        cells = list(affine_cells(n))
        if len(cells) != expected:
            raise AssertionError(('missing affine spaces',n,len(cells)))
        # Only support and binary denominators enter the two inequalities.
        patterns = {pattern(v) for v in product((-1,1),repeat=1<<n)}
        for ds in patterns:
            if ds[0] == 0:  # the two constant functions
                continue
            for codim, cell in cells:
                check(ds, codim, cell)
        print('PASS',n,'bits,',1<<(1<<n),'truth tables,',len(patterns),
              'denominator patterns,',len(cells),'affine cells')


def sample():
    rng = Random(91832)
    for n in range(5,11):
        for run in range(150):
            size = 1<<n
            if run%2:
                values = rng.choices([1,-1],k=size)
            else:
                # Include compositions and sparse perturbations.
                cut = rng.randrange(1,n)
                rows = rng.choices([1,-1],k=1<<cut)
                cols = rng.choices([1,-1],k=1<<(n-cut))
                values = [a*b for a in rows for b in cols]
                for i in rng.sample(range(size),rng.choice([0,0,2,4,8])):
                    values[i] *= -1
            ds = pattern(values)
            if ds[0] == 0:
                continue
            cell = list(range(size))
            for t in range(n+1):
                check(ds,t,cell)
                if t < n:
                    while True:
                        mask = rng.randrange(1,size)
                        bit = rng.randrange(2)
                        half = [x for x in cell if (mask & x).bit_count()%2==bit]
                        if len(half)*2 == len(cell):
                            cell = half
                            break
    print('PASS. Seeded samples on 5 through 10 bits with nested affine cells.')


if __name__ == '__main__':
    small()
    sample()
