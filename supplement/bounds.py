"""Outward dyadic arithmetic and one-variable Taylor enclosures, standard library only."""
from functools import lru_cache
from typing import NamedTuple
from fractions import Fraction

BITS = 160
SCALE = 1 << BITS


def need(ok, message):
    if not ok:
        raise ArithmeticError(message)


class Box(NamedTuple):
    lo: int
    hi: int

    def __neg__(x):
        return Box(-x.hi, -x.lo)

    def __add__(x, y):
        if isinstance(y, int):
            y = integer(y)
        if not isinstance(y, Box):
            return NotImplemented
        return Box(x.lo + y.lo, x.hi + y.hi)

    __radd__ = __add__

    def __sub__(x, y):
        return x + (-y)

    def __rsub__(x, y):
        return (-x) + y

    def __mul__(x, y):
        if isinstance(y, int):
            return Box(x.lo*y, x.hi*y) if y >= 0 else Box(x.hi*y, x.lo*y)
        if not isinstance(y, Box):
            return NotImplemented
        z = (x.lo*y.lo, x.lo*y.hi, x.hi*y.lo, x.hi*y.hi)
        return Box(min(z) >> BITS, -((-max(z)) >> BITS))

    __rmul__ = __mul__

    def __truediv__(x, y):
        if isinstance(y, int):
            need(y > 0, 'positive divisor required')
            return Box(x.lo // y, -(-x.hi // y))
        if y.hi < 0:
            return (-x) / (-y)
        need(y.lo > 0, 'division by box containing zero')
        a = y.hi if x.lo >= 0 else y.lo
        b = y.lo if x.hi >= 0 else y.hi
        return Box((x.lo << BITS) // a, -((-x.hi << BITS) // b))

    def mag(x):
        if x.lo >= 0:
            return x
        if x.hi <= 0:
            return -x
        return Box(0, max(-x.lo, x.hi))

    def hull(x, y):
        return Box(min(x.lo, y.lo), max(x.hi, y.hi))

    def show(x, digits=16):
        def fmt(num):
            a, b = divmod(abs(num), 10**digits)
            return ('-' if num < 0 else '') + str(a) + '.' + str(b).zfill(digits)
        return '[' + fmt(x.lo*10**digits//SCALE) + ', ' + fmt(-(-x.hi*10**digits//SCALE)) + ']'


def integer(n):
    need(type(n) is int, 'exact integer required')
    return Box(n << BITS, n << BITS)


def rat(s):
    x = Fraction(s)
    return integer(x.numerator) / x.denominator


ZERO, ONE = integer(0), integer(1)


def log_reduced(u, v):
    # ln(u/v), 1 <= u/v <= 2.  The omitted tail is at most
    # 2*(1/3)^129 / (1-1/9) < 1 ulp.
    need(v <= u <= 2*v and v > 0 and 9*SCALE < 4 * 3**129, 'log range')
    t = integer(u-v) / (u+v)
    z = t*t
    s = ZERO
    for k in range(127, 0, -2):
        s = s*z + ONE/k
    return 2*t*s + Box(0, 1)


INV = ONE / log_reduced(2, 1)


@lru_cache(maxsize=65536)
def log_point(u):
    need(u > 0, 'log of nonpositive number')
    k = u.bit_length()-1
    if u == 1 << k:
        return integer(k - BITS)
    return k - BITS + INV*log_reduced(u, 1 << k)


def lg(x):
    return Box(log_point(x.lo).lo, log_point(x.hi).hi)


@lru_cache(maxsize=65536)
def h(x):
    # h(x) = -x^2 log2(x^2)
    r = x.mag()
    if r.hi == 0:
        return ZERO
    if r.lo == 0:
        need(2*r.hi <= SCALE, 'entropy monotonicity range')
        return Box(0, h(Box(r.hi, r.hi)).hi)
    return -2*r*r*lg(r)


class T(NamedTuple):
    """Encloses c + b*s + b^2*r(b) for every b in the given domain."""
    c: Box
    s: Box = ZERO
    r: Box = ZERO

    def slope(x):
        return x.s + domain*x.r

    def val(x):
        return x.c + domain*x.slope()

    def __neg__(x):
        return T(-x.c, -x.s, -x.r)

    def __add__(x, y):
        if isinstance(y, T):
            return T(x.c+y.c, x.s+y.s, x.r+y.r)
        return T(x.c+y, x.s, x.r)

    __radd__ = __add__

    def __sub__(x, y):
        return x + (-y)

    def __rsub__(x, y):
        return (-x) + y

    def __mul__(x, y):
        if not isinstance(y, T):
            return T(x.c*y, x.s*y, x.r*y)
        if x == UNIT:
            return y
        if y == UNIT:
            return x
        if x == NIL or y == NIL:
            return NIL
        return T(x.c*y.c, x.c*y.s + x.s*y.c,
                 x.c*y.r + x.r*y.c + x.slope()*y.slope())

    __rmul__ = __mul__


NIL, UNIT, VAR = T(ZERO), T(ONE), T(ZERO, ONE)
domain = None


def set_domain(interval):
    global domain
    need(0 < interval.lo <= interval.hi, 'empty or nonpositive interval')
    domain = interval
    log_series.cache_clear()
    h_series.cache_clear()


@lru_cache(maxsize=32768)
def log_series(x):
    a = x.c
    z = a.hull(x.val())
    need(z.lo > 0, 'logarithm near zero')
    y = x.slope() / z
    return T(lg(a), INV*x.s/a, INV*(x.r/a - (y*y)/2))


@lru_cache(maxsize=32768)
def h_series(x):
    a, t = x.c, x.slope()
    if a == ZERO:
        return T(ZERO, ZERO, h(t) - 2*t*t*lg(domain))
    z = a.hull(x.val())
    need(z.lo > 0 or z.hi < 0, 'h Taylor crosses zero')
    L = -2*lg(a.mag())
    deriv = 2*a*(L-INV)
    # Half h''(a) = L-3/ln(2), and h'''(u)/6 = -2/(3u ln(2)).
    rem = (2*INV*domain*t)/(3*z)
    return T(h(a), deriv*x.s, deriv*x.r + t*t*(L-3*INV-rem))
