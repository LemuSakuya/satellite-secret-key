"""Integer interval arithmetic, entropy and observer channels."""

from bisect import bisect_left
from collections import Counter
from math import gcd
from fractions import Fraction as F
from functools import lru_cache

if not __debug__:
    raise RuntimeError("Checks require Python assertions")

S = 1 << 128
WIDTH = DEPTH = 256
GRID = [1 - F(j, WIDTH) ** 3 for j in range(WIDTH, -1, -1)]


def ceildiv(x, y):
    return -((-x) // y)


class I:
    """Outward interval, stored as a pair of multiples of 1/S."""

    __slots__ = ("l", "u")

    def __init__(self, l, u):
        assert l <= u
        self.l, self.u = l, u

    def __add__(self, y):
        y = box(y)
        return I(self.l + y.l, self.u + y.u)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.u, -self.l)

    def __sub__(self, y):
        return self + (-box(y))

    def __rsub__(self, y):
        return box(y) + (-self)

    def __mul__(self, y):
        y = box(y)
        vals = self.l * y.l, self.l * y.u, self.u * y.l, self.u * y.u
        return I(min(vals) // S, ceildiv(max(vals), S))

    __rmul__ = __mul__

    def __truediv__(self, y):
        y = box(y)
        assert y.l > 0
        return self * I(S * S // y.u, ceildiv(S * S, y.l))

    def __pow__(self, n):
        assert n >= 0
        if not n:
            return box(1)
        z = self ** (n // 2)
        return z * z * self if n % 2 else z * z

    def __str__(self):
        digits = 23
        factor = 10**digits

        def fmt(k):
            sign = "-" if k < 0 else ""
            q, r = divmod(abs(k), factor)
            return f"{sign}{q}.{r:0{digits}d}"

        return (
            "["
            + fmt(self.l * factor // S)
            + ", "
            + fmt(ceildiv(self.u * factor, S))
            + "]"
        )


def box(v):
    if isinstance(v, I):
        return v
    p = F(v)
    return I(p.numerator * S // p.denominator, ceildiv(p.numerator * S, p.denominator))


def ln_ratio(a, b):
    """Natural logarithm for 1 <= a/b <= 2."""
    assert b <= a <= 2 * b
    x = box(F(a - b, a + b))
    x2, p, z = x * x, x, box(0)
    for j in range(48):
        z += 2 * p / (2 * j + 1)
        p *= x2
    # The discarded positive series is bounded by 2*(1/3)^97/(97*(1-1/9)).
    assert 18 * S < 8 * 97 * 3**97
    return I(z.l, z.u + 1)


LN2 = ln_ratio(2, 1)


def log2_fixed(x):
    assert x > 0
    b = 1 << (x.bit_length() - 1)
    return ln_ratio(x, b) / LN2 + x.bit_length() - 1 - 128


def lg(x):
    x = box(x)
    return I(log2_fixed(x.l).l, log2_fixed(x.u).u)


def h(x):
    x = box(x)
    return -x * lg(x) - (1 - x) * lg(1 - x)


def prob(m):
    return F(4352**m, 4352**m + 5648**m)


ERASED = box(1), [0] * DEPTH


def lower(x):
    return (S * x.numerator) // x.denominator


def down(x, n=22):
    k = x.l * 10**n // S
    return f"{k//(10**n)}.{k%(10**n):0{n}d}"


@lru_cache(None)
def binary_entropy(r):
    return h((1 - r) / 2) if r < 1 else box(0)


@lru_cache(None)
def small_lg(j):
    return lg(j) - 10


@lru_cache(None)
def tangent(j):
    a, b = GRID[j - 1], GRID[j]
    v = (a + b) / 2
    return binary_entropy(v), lg((1 - v) / (1 + v)) / 2


def posterior(pairs, need_moments):
    """Entropy interval and optionally lower bounds on even moments."""
    mass = [0] * len(GRID)
    first = mass.copy()
    for (x, y), n in pairs.items():
        assert x >= y > 0
        j = max(1, bisect_left(GRID, F(x - y, x + y)))
        mass[j] += (x + y) * n
        first[j] += (x - y) * n
    total = sum(mass)
    lo = hi = box(0)
    Z = [0] * DEPTH
    for j, m in enumerate(mass):
        if not m:
            continue
        a, b = GRID[j - 1], GRID[j]
        w = F(m, total)
        t = F(first[j], m)
        assert a <= t <= b
        q = (b - t) / (b - a)
        lo += w * (binary_entropy(a) * q + binary_entropy(b) * (1 - q))
        v, slope = tangent(j)
        hi += w * (v + slope * (t - (a + b) / 2))
        if need_moments:
            x = lower(w)
            r = lower(t * t)
            for l in range(DEPTH):
                x = x * r // S
                Z[l] += x
    return I(lo.l, min(hi.u, S)), Z


BLANK = ((1, 1, 1),)


def terms(rows):
    """An unordered likelihood pair (a,b) of multiplicity c has mass c(a+b)."""
    out = Counter()
    for a, b, c in rows:
        assert min(a, b, c) > 0
        g = gcd(a, b)
        out[max(a, b) // g, min(a, b) // g] += c * g
    return tuple(sorted((a, b, c) for (a, b), c in out.items()))


def volume(s):
    return sum((x + y) * c for x, y, c in s)


@lru_cache(None)
def parity(a, b):
    out = terms((x * u + y * v, x * v + y * u, c * d) for x, y, c in a for u, v, d in b)
    assert volume(out) == volume(a) * volume(b)
    return out


@lru_cache(None)
def shared(a, b):
    out = terms(
        (x * u, y * v, c * d)
        for x, y, c in a
        for z, t, d in b
        for u, v in ((z, t), (t, z))
    )
    assert volume(out) == volume(a) * volume(b)
    return out


@lru_cache(None)
def channel(s):
    return posterior({(x, y): c for x, y, c in s}, True)


def mix(weighted):
    den = sum(w for w, _ in weighted)
    assert den > 0 and all(w > 0 for w, _ in weighted)
    probs = [(w / den, channel(z)) for w, z in weighted]
    v = sum((wt * ch[0] for wt, ch in probs), box(0))
    z = [int(sum(wt * ch[1][j] for wt, ch in probs)) for j in range(DEPTH)]
    return v, z


def group(src):
    bins = [[0, 0] for _ in range(64)]
    for x, y, n in src:
        assert x >= y > 0
        j = 64 * (x - y) // (x + y)
        bins[j][0] += n * x
        bins[j][1] += n * y
    out = terms((x, y, 1) for x, y in bins if x)
    assert volume(out) == volume(src)
    return out


def coarse(law):
    """Use an eight-bin reliability observation in later lower calls."""
    bins = [[0, 0] for _ in range(8)]
    for x, y, w in law:
        j = (8 * (x - y)) // (x + y)
        bins[j][0] += w * x
        bins[j][1] += w * y
    signals = Counter()
    for x, y in bins:
        if x:
            signals[x, y] += 1
            signals[y, x] += 1
    return signals
