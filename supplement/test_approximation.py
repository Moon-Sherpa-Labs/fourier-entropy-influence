"""Finite diagnostic for Sections 2 and 2.1 of UNIVERSAL.md.

All 4-bit signs. Integer arithmetic only, including the floor of the
entropy-dependent scale times each coefficient. No external libraries.
"""
from functools import lru_cache
from math import prod


def require(truth, msg):
    if not truth:
        raise ArithmeticError(msg)


def walsh_numerators(mask, size):
    data = [1 if mask & (1 << k) else -1 for k in range(size)]
    step = 1
    while step < size:
        for i in range(0, size, 2 * step):
            for j in range(i, i + step):
                lo, hi = data[j], data[j + step]
                data[j], data[j + step] = lo + hi, hi - lo
        step *= 2
    return data


@lru_cache(None)
def truncations(size, magnitudes):
    # Write p_i = u_i^2 / L and a = 2^(3H/2). Then
    # a^(2L) = 2^(3LH) = (L^L / product_i (u_i^2)^(u_i^2))^3.
    L = size * size
    top = L ** (3 * L)
    bottom = prod((v*v) ** (3*v*v) for v in magnitudes if v)
    result = {}
    for v in set(magnitudes):
        if v == 0:
            result[v] = 0
            continue
        # floor(a*v/size) is positive exactly when -log2(p_i) <= 3H.
        goal = top * v ** (2 * L)
        left, right = 0, 1
        while (right * size) ** (2 * L) * bottom <= goal:
            right *= 2
        while left + 1 < right:
            mid = (left + right) // 2
            if (mid * size) ** (2 * L) * bottom <= goal:
                left = mid
            else:
                right = mid
        result[v] = left
    return result, top, bottom


def run(n):
    size = 1 << n
    L = size ** 2
    degrees = [s.bit_count() for s in range(size)]
    for mask in range(1 << size):
        u = walsh_numerators(mask, size)
        require(sum(v*v for v in u) == L, 'Parseval')
        deg = max(k for k, v in zip(degrees, u) if v)
        require(all((v << deg) % size == 0 for v in u), 'quantization')
        influence_num = sum(k*v*v for k, v in zip(degrees, u))
        floors, top, bottom = truncations(size, tuple(sorted(map(abs, u))))
        g = [0 if k*L > 3*influence_num else
             (1 if v >= 0 else -1) * floors[abs(v)]
             for k, v in zip(degrees, u)]
        kept = sum(v*v for v, w in zip(u, g) if w)
        require(3*kept >= L, 'retained mass')
        norm_sq = sum(w*w for w in g)
        require(norm_sq > 0 and norm_sq**L * bottom <= top, 'norm')
        dot_num = sum(v*w for v, w in zip(u, g))
        require(dot_num > 0 and 27*dot_num**2 >= 8*L*norm_sq, 'correlation')
        require(L*max(k for k, w in zip(degrees, g) if w) <= 3*influence_num, 'degree')
    print(f'PASS. {1 << size} signs on {n} bits. Exact integer checks for the rounding argument.')


if __name__ == '__main__':
    run(4)
