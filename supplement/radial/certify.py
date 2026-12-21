"""Integer enclosure certificate. Natural logs. No table pruning."""
from math import comb
from functools import lru_cache
import hashlib
from pathlib import Path
import sys

S = 1 << 60
B = 1 << 15
K = 18

def need(ok, *args):
    if not ok:
        raise ArithmeticError(args)

def ceildiv(x, y):
    return -((-x)//y)

@lru_cache(None)
def small_log(a, b):
    """S ln(a/b) bracketed by integers. Series variable z in [0,1/3]."""
    need(b <= a <= 2*b and b > 0)
    if a == b:
        return 0, 0
    t = (a-b)*S
    lo, hi = t//(a+b), ceildiv(t, a+b)
    base_lo, base_hi = lo*lo//S, ceildiv(hi*hi, S)
    left = right = 0
    for j in range(1, 2*K, 2):
        left += 2*lo//j
        right += ceildiv(2*hi, j)
        lo, hi = lo*base_lo//S, ceildiv(hi*base_hi, S)
    # Sum of the remaining odd powers bounded using 1/(1-z^2) <= 9/8.
    right += ceildiv(9*hi, 4*(2*K+1))
    return left, right

L, U = small_log(2, 1)

def logint(x, coarse=False):
    need(x > 0)
    j = x.bit_length()-1
    if coarse and j > 15:
        a = x >> (j-15)
        lo = small_log(a, B)[0]
        hi = small_log(a+1, B)[1]
    else:
        lo, hi = small_log(x, 1 << j)
    return j*L+lo, j*U+hi

def analytic_constants():
    need(L*1000 > 693*S and U*10000 < 6932*S)
    need(logint(3)[0] > S)
    need(10*L-logint(3)[1] > 583*S//100)
    # x = (a-b)/(a+b). D = (a log(2a)+b log(2b))/(a+b)-log(a+b).
    for a,b,minimum in [(5,3,270), (3,1,200), (31,1,64)]:
        y = a+b
        w = a-b
        D = a*logint(2*a)[1]+b*logint(2*b)[1]-y*logint(y)[0]
        need((L*w-D)*y*y*1000 - (S-L)*(y*y-w*w)*w*1000 > minimum*S*w*y*y, a,b)
    print('Analytic constants certified, including the three G values.')
    print('Scale', S, 'ln(2) bracket', L, U)

def exact_prices(n):
    """Z and n h(d/n) with upper rounding on a common scale."""
    Z = 0
    costs = [0]*(n+1)
    for d in range(1,n+1):
        t = d**d * (n-d)**(n-d)
        Z += comb(n,d)*t
        costs[d] = n*logint(n)[1]-logint(t)[0]
    return logint(Z)[1]-n*logint(n)[0], costs

def threshold(n,r,costs,bin_n):
    # Nonconstant Walsh numerators of the lower ball, times two.
    # The coefficient depends only on d. Sum the outer shell on n-1 bits.
    pw = [0]
    for d in range(1,n+1):
        z = sum((-1)**j*comb(d-1,j)*comb(n-d,r-j)
                for j in range(min(d-1,r)+1))
        pw.append(4*bin_n[d]*z*z)
    return (sum(pw), sum(d*w for d,w in enumerate(pw)),
            sum(z*w for z,w in zip(costs,pw)))

def certificate(n):
    precise = n <= 80
    if precise:
        logZ, costs = exact_prices(n)
        bin_n = [comb(n,j) for j in range(n+1)]
    else:
        logZ = logint(n)[1]
    N = 1 << n
    stack = []
    tails = 0
    shell = 1
    for r in range((n+1)//2):
        tails += shell
        # All costs below are in units 1/(S*4^n).
        v = 4*tails*(N-tails)
        i = 2*(n-r)*shell*N
        minuslogv = 2*n*U - logint(v,coarse=not precise)[0]
        if precise:
            var, energy, m = threshold(n,r,costs,bin_n)
            need((var,energy)==(v,i), n,r)
        else:
            bound = 2*U+ceildiv(8*(S-L)*(r+1)*(n-r-1),n*n)
            m = bound*i
        uniform = 4*L*i-v*(S+minuslogv+n*U)
        slack = 4*L*i-v*(S+minuslogv+logZ)-m
        stack.append((uniform,slack,i))
        shell = shell*(n-r)//(r+1)
    # Suffix min is a lower bound on the contribution of any one deep cut.
    last = []
    for _,slack,_ in reversed(stack):
        last.append(min(slack,last[-1]) if last else slack)
    last.reverse()
    debt = 0
    for t,(uniform,slack,i) in enumerate(stack):
        if last[t] >= debt:
            break
        need(uniform >= 0, 'no switch',n,t)
        debt += 2*max(0,-slack)
    else:
        # Only the uniform bound is needed when no deep index is available.
        t = len(stack)
    def ranges(col):
        groups = []
        for j,s in enumerate(stack):
            if s[col] >= 0:
                continue
            if groups and j==groups[-1][1]+1:
                groups[-1][1] = j
            else:
                groups.append([j,j])
        return '|'.join(str(i) if i==j else f'{i}-{j}' for i,j in groups) or '-'
    mode = 'exact_weights' if precise else 'walk_bound'
    # Normalize by a common factor to keep the ledger compact.
    margin = (last[t]-debt)//(S*N) if t<len(stack) else 'NA'
    return f'{n},{mode},{len(stack)},{t},{ranges(0)},{ranges(1)},{margin}', len(stack), t

def main():
    analytic_constants()
    rows = ['n,estimate,representatives,switch_at,uniform_uncertified,degree_uncertified,margin_times_2_to_n_floored']
    total = 0
    cases = {}
    for n in range(1,1024):
        line,count,t = certificate(n)
        total += count
        cases[t] = cases.get(t,0)+1
        rows.append(line)
    need(total == 512**2)
    data = ('\n'.join(rows)+'\n').encode()
    dest = Path(__file__).with_name('switches.csv')
    if sys.argv[1:] == ['--record']:
        with dest.open('xb') as out:
            out.write(data)
    else:
        need(not sys.argv[1:] and dest.read_bytes()==data)
    print('Dimensions 1..1023, reflected threshold representatives', total)
    print('Switch index and number of dimensions', sorted(cases.items()))
    print('CSV SHA256', hashlib.sha256(data).hexdigest())
    print('All required lower margins nonnegative in integer enclosures.')

if __name__=='__main__':
    main()
