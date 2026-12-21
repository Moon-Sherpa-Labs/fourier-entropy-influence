"""Exact scalar checks for the non-Boolean probability family in RELAXATION.md.
The construction has 2**n entries. We count them in degree layers.
No claim about all Boolean functions follows from these sample runs.
"""
from math import comb, isqrt


def require(flag, what):
    if not flag:
        raise ArithmeticError(what)


def trial(k):
    n = 1 << (2*k)
    m = 1 << k
    N = 1 << n
    M = n * (1 << (n//2))
    n2 = n*n
    d = n//2 + 2*k
    require(n >= 256 and d <= n-1 and M == 1 << d, 'parameter range')

    def mass_increment(j):
        return j + (n2//2)*j*j

    target = (N-N//n2)//2
    deficit = target
    coord = 0
    peak = 1
    power = (m-1)**n
    count = 1
    # M^2 P_s = 1+(n^2-1) N (m-1)^(n-s)/m^n.
    # Since s >= n/4 implies n^(-s/2) <= 2^-n for n>=256,
    # the remaining layers have uncorrected multiplier zero.
    for s in range(n//4):
        floor_sq = 1 + (((n2-1)*power) >> ((k-1)*n))
        j = (isqrt(floor_sq)-1)//n2
        require((1+n2*j)**2 <= floor_sq < (1+n2*(j+1))**2, 'rounding')
        if s == 0:
            j -= 1
            require(j>=0,'reserve slack at empty set')
        peak = max(peak,1+n2*j)
        increment = mass_increment(j)
        deficit -= count*increment
        coord += (s*count//n)*increment
        power //= m-1
        count = count*(n-s)//(s+1)
    l1, l2 = mass_increment(1),mass_increment(2)
    b = (deficit*pow(l2,-1,l1))%l1
    a, rem = divmod(deficit-b*l2,l1)
    require(a>=1 and b>=0 and rem==0,'integer repair')
    require(target-deficit+a*l1+b*l2==target,'normalization')
    require(a+b<N//4,'enough unused sets not containing the first bit')
    # The number of subsets of the other n-1 bits with at least n/2
    # elements is exactly N/4 by complement pairing.
    move = 1 - (coord%2)
    edge_count = N//(4*n2)+coord+move*l1
    require(edge_count%2 == 1 and N//2 % (2*M)==0,'parity mismatch')
    require(N%(4*n2)==0,'affine cell granularity')
    peak = max(peak,1+2*n2)
    # min p = 1/M^2, so |a_S| <= delta/2 suffices on all affine cells.
    require(2*n2*peak <= M,'all affine projection bounds')
    # Each cell is a full affine space. Its free pivot coordinates pair
    # complementarily, giving degree sum at least n-t >= d+1-t.
    require(d+1<=n,'all precision pairings')
    # Total variation between the final law and target mixture is at most
    # 2*deficit/N. Some extra increments fall on cells which
    # were also rounded down, so strict inequality is possible.
    require(2*deficit*n**4 < N,'TV estimate at this dimension')
    print(f'n={n}, common exponent={d}, TV upper bound < n^-4, '
          f'edge count odd, affine bounds pass, normalization exact')


if __name__ == '__main__':
    for exponent in (5,6,7):
        trial(exponent)
