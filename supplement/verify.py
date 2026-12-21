"""Check an explicit lower bound for the Fourier entropy-influence constant.
Run with Python 3.10+ from this directory. No package dependencies or network.
See PROOF.md for the Boolean construction and the meaning of each calculation.
"""
from collections import Counter
from functools import lru_cache
from typing import NamedTuple
import bounds as ar
from bounds import (Box, T, ZERO, ONE, NIL, UNIT, VAR, INV, h, h_series,
                    lg, log_series, need, rat)

TARGET = rat("6.5218511676905")
LOW, CUT, HIGH = map(rat, ("0.00005560", "0.00005563", "0.00005580"))
Q = ONE / 256
P = range(9)
MASKS = range(512)
AXES = (1, 2, 3, 6)
CORNERS = (4, 5, 7, 8)


def point(i, j):
    return 3*(i % 3) + j % 3


def geometry():
    # Positive row or column, negative diagonal, and the nine free edges.
    families = []
    for u, v in [(1, 0), (0, 1), (1, 1), (1, -1)]:
        families.append({sum(1 << point(i+u*t, j+v*t) for t in range(3))
                         for i in range(3) for j in range(3)})
    rows = families[0] | families[1]
    diags = families[2] | families[3]
    out = []
    for x in MASKS:
        plus = any(x & r == r for r in rows)
        minus = any(x & d == 0 for d in diags)
        need(not (plus and minus), 'ambiguous winner')
        out.append(int(plus) - int(minus))
    need(Counter(out) == {-1:247, 0:18, 1:247}, 'winning totals')
    sign = [[0 if i == j else 1 if i//3 != j//3 and i%3 != j%3 else -1
             for j in P] for i in P]
    free = [sum(1 << j for j in P if signs[j] == 1) for signs in sign]
    need({v for i, u in enumerate(free) for v in (u, u | (1 << i))}
         == {x for x in MASKS if out[x] == 0}, 'free edges')
    for x in MASKS:
        for j in P:
            y = x | (1 << j)
            if x == y:
                continue
            need(out[x] <= out[y], 'core monotonicity')
            if out[x] == out[y] == 0:
                need(x == free[j], 'free edge isolation')
    # Integer Fourier numerators with common denominator 256.
    L, E, D = [], [], []
    for s in MASKS:
        def chi(x):
            return (-1)**((s & (511-x)).bit_count())
        r = sum(v*chi(x) for x, v in enumerate(out))
        need(r % 2 == 0, 'integral scaling')
        L.append(r//2)
        E.append([0 if (s >> j) & 1 else chi(free[j]) for j in P])
        D.append([-chi(free[j]) if (s >> j) & 1 else 0 for j in P])
    need(all(L[1 << j] == 57 and sum(D[1 << j]) == 1 for j in P), 'slopes')
    return L, E, D, sign


L, E, D, SIGNS = geometry()


class Gate(NamedTuple):
    # mean, coefficient of the seed potential, lower bound on the remainder,
    # slope in an optional distinguished bit
    mean: T = NIL
    weight: Box = ZERO
    score: T = NIL
    mark: T = NIL


FAIR = Gate()
SEED = Gate(VAR, ONE)


def setup(C, depth):
    # A_0 uses private fair bits. A_j uses four A_{j-1} in each free edge.
    m, old = ZERO, ZERO
    for level in range(depth+1):
        p = Q*(57+m)
        hcore = sum((h(Q*(l + sum(d)*m)) for l, d in zip(L,D)), ZERO)
        score = hcore + Q*(144 - 266*C + 9*(old-h(m)-16*m*m))
        g = Gate(NIL, ZERO, T(score), T(p))
        if level == depth-1:
            A = g
        if level == depth:
            return A, g
        m, old = p*p*p*p, (1+p)*(1+p*p)*score
    raise ArithmeticError('invalid depth')


def chain(G, length):
    ans = Gate(mark=UNIT)
    for _ in range(length):
        ans = Gate(score=G.score+G.mark*ans.score, mark=G.mark*ans.mark)
    return ans


def biased_core(coeff, x, v, C):
    # Taylor shift of the uniform multilinear polynomial. The square weight
    # for a monomial gains a factor v_i for each selected coordinate.
    weights = [UNIT]*512
    for i in P:
        if x[i] == NIL:
            continue
        mask = 1 << i
        for s in MASKS:
            if not s & mask:
                coeff[s] += x[i]*coeff[s+mask]
                weights[s+mask] = weights[s]*v[i]
    mean = coeff[0]
    deriv = [coeff[1 << j] for j in P]
    var = 1 - mean*mean
    score = var*(C+log_series(var)) - C*sum((r*w for r,w in zip(deriv,v)), NIL)
    for (a,w), count in Counter(zip(coeff[1:],weights[1:])).items():
        score += count*w*(h_series(a) - a*a*log_series(w))
    return mean, deriv, score


@lru_cache(maxsize=512)
def event(terms):
    prob, bonus = T(Q), T(16*ONE)
    for t in terms:
        if t == NIL:
            continue
        prob *= 1+t
        u, v = log_series(1+t), log_series(1-t)
        bonus -= u + ((1+t)*u+(1-t)*v)*(ONE/2)
    return prob, bonus


def combine(inputs, private, C, active, *, uniform_origin=True):
    # All nine private gates have the corresponding mean as their marked
    # input. Their weight and score EXCLUDE the cost of providing that input.
    x = [g.mean for g in inputs]
    v = [1-t*t for t in x]
    a = [g.mark for g in private]
    offset = [g.mean-t*r for g,t,r in zip(private,x,a)]
    # At b=0 all nine marks have the same exact slope (see proof).
    # Avoid interval dependency when the signed sum cancels.
    if uniform_origin:
        need(all(u.c == ZERO for u in offset), 'offset intercept')
        need(all(v.c.lo <= a[0].c.hi and v.c.hi >= a[0].c.lo for v in a), 'mark intercept')
    need(len(inputs) == len(private) == 9, 'nine inputs per core')
    need(all((ONE - t.val().mag()).lo > 0 for t in x), 'nondegenerate bias')
    coeff = []
    for s in MASKS:
        k = T(L[s]*ONE)
        for j in P:
            if D[s][j]:
                k += D[s][j]*a[j]
            elif offset[j] != NIL:
                k += E[s][j]*offset[j]
        intercept = L[s] + sum(D[s])*a[0].c if uniform_origin else k.c
        coeff.append(T(Q*intercept, k.s*Q, k.r*Q))
    mean, slope, score = biased_core(coeff, x, v, C)
    w = ZERO
    for j, child in enumerate(inputs):
        need(slope[j].val().lo >= 0, 'negative pivotal probability')
        w += slope[j].val()*child.weight
        score += slope[j]*child.score
        prob, bonus = event(tuple(t*k for t,k in zip(x,SIGNS[j]) if k))
        need(prob.val().lo > 0, 'zero-probability edge')
        y = private[j]
        if j not in active:
            need(x[j].val().mag().hi <= rat("0.001").lo, 'passive bias')
            # Here y.score is the unperturbed score of the balanced chain.
            m = a[j]
            private_value = y.score - h_series(m) - C*(1-m)
            private_value -= x[j]*x[j]*(ONE/30)
            score += prob*(private_value + (1-m*m)*bonus)
            continue
        # The two pure coefficients from the marked input stay in the core.
        mass = 1-y.mean*y.mean
        pure = v[j]*a[j]*a[j]
        other = y.score - mass*log_series(mass) - v[j]*h_series(a[j])
        other += pure*log_series(v[j]) - C*(mass-v[j]*a[j])
        score += prob*(other + (mass-pure)*bonus)
        w += prob.val()*y.weight
    return Gate(mean, w, score, slope[0]*inputs[0].mark)


def passive(g, t):
    return g._replace(mean=t*g.mark)


def check_passive(g):
    # Sufficient bound for the entropy loss at a biased marker, PROOF §5.1.
    m = g.mark.val()
    need((m-rat("0.0024")).lo > 0 and (rat("0.0025")-m).lo > 0, 'marker range')
    need(((ONE/30)-m*(3*INV+2*lg(21*ONE))).lo > 0, 'passive cost bound')


def trial(domain, C=TARGET, verbose=True):
    ar.set_domain(domain)
    event.cache_clear()
    before, A = setup(C, 11)
    pA, pF = chain(before,4), chain(A,4)
    check_passive(pA)
    check_passive(pF)

    def standard(inputs, edge=pA):
        return combine(inputs, [passive(edge,g.mean) for g in inputs], C, ())

    up = [SEED]
    for _ in range(3):
        up.append(standard([up[-1]]*9))
    corner = standard([chain(A,3)] + [up[2]]*8)

    def joint(prev, sides):
        mark = Gate(mean=prev.mean, mark=UNIT)
        for k,side in enumerate([up[3], *sides]):
            inp = [mark]+[side if j in AXES else FAIR for j in range(1,9)]
            if k == 0:
                priv = [corner if j in CORNERS else passive(pF,g.mean)
                        for j,g in enumerate(inp)]
                mark = combine(inp,priv,C,CORNERS)
            else:
                mark = standard(inp,pF)
        return combine([prev]*9,[mark]*9,C,P)

    def stage(prev, schedule):
        row = [FAIR]
        for action in schedule:
            row.append(joint(row[-1], [SEED if i == -1 else prev[i] for i in action]))
        return row

    a = stage([FAIR], [(-1,0,0)]*7)
    d = stage(a, [(-1,3,4)]*3+[(7,0,0)]*2+[(6,0,0),(0,0,0)])
    reports = []
    for name,slot in [('up',1), ('down',0)]:
        out = stage(d,[(7,slot,5),(7,3,3),(7,3,2),(7,3,0),(7,0,0),(6,0,0),(0,0,0)])[-1]
        need(out.mean.c == ZERO, 'intercept')
        ratio = out.mean.slope()
        def quad(q):
            return out.score.c + q*(out.score.s + q*out.score.r)
        need(out.score.r.hi < 0, 'concave lower polynomial')
        # Only a lower bound is used. The polynomial with the three lower
        # endpoints as coefficients is concave, so its minimum is at an endpoint.
        gain = min(quad(Box(domain.lo,domain.lo)).lo, quad(Box(domain.hi,domain.hi)).lo)
        need(gain > 0, 'nonpositive score')
        if verbose:
            print(name,'M/b',ratio.show(), 'W',out.weight.show(),
                  'M/b-W',(ratio-out.weight).show(), 'score lower bound in',Box(gain,gain).show())
        reports.append((ratio,out.weight,gain))

    close = standard([FAIR]+[SEED if i in AXES else Gate(-VAR,ONE) for i in range(1,9)])
    if verbose:
        print('closing score',close.score.val().show())
    return reports,close.score.val()


def certify(data):
    reports, close = data
    need(len(reports) == 2, 'two transitions')
    need(close.lo > rat("0.0000000073").hi, 'closing score')
    for j, (r,w,g) in enumerate(reports):
        left, right = (LOW,CUT) if j == 0 else (CUT,HIGH)
        need((r*left-LOW).lo > 0 and (HIGH-r*right).lo > 0, 'invariance')
        need(w.lo >= 0 and (rat("0.999999")*r-w).lo >= 0, 'normalized weight')
        need(g > rat("0.000000000030").hi, 'round score')
    seed = 117*ONE/(2**21)
    need((seed-LOW).lo > 0 and (HIGH-seed).lo > 0, 'seed')
    need((22*TARGET+1-3000000*LOW).hi < 0, 'initial normalized potential')
    need((rat("0.0000005")*HIGH-rat("0.000000000030")).hi < 0, 'increment')
    need(2**24 > 6000001, 'iteration count')


if __name__ == '__main__':
    print('Checking C in',TARGET.show(), 'for b in',LOW.hull(HIGH).show())
    certify(trial(LOW.hull(HIGH)))
    print('PASS. Both branches, all biases, and the balanced closing gate.')
