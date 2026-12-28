"""Outward integer intervals and logarithms for the certificate."""
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Checks require Python assertions")

S = 1 << 128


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
        vals = self.l*y.l, self.l*y.u, self.u*y.l, self.u*y.u
        return I(min(vals)//S, ceildiv(max(vals), S))

    __rmul__ = __mul__

    def __truediv__(self, y):
        y = box(y)
        assert y.l > 0
        return self * I(S*S//y.u, ceildiv(S*S, y.l))

    def __pow__(self, n):
        assert n >= 0
        if not n:
            return box(1)
        z = self ** (n//2)
        return z*z*self if n % 2 else z*z

    def __str__(self):
        digits = 23
        factor = 10**digits
        def fmt(k):
            sign = "-" if k < 0 else ""
            q, r = divmod(abs(k), factor)
            return f"{sign}{q}.{r:0{digits}d}"
        return "[" + fmt(self.l*factor//S) + ", " + fmt(ceildiv(self.u*factor, S)) + "]"


def box(v):
    if isinstance(v, I):
        return v
    p = F(v)
    return I(p.numerator*S//p.denominator, ceildiv(p.numerator*S, p.denominator))


def ln_ratio(a, b):
    """Natural logarithm for 1 <= a/b <= 2."""
    assert b <= a <= 2*b
    x = box(F(a-b, a+b))
    x2, p, z = x*x, x, box(0)
    for j in range(48):
        z += 2*p / (2*j+1)
        p *= x2
    # The discarded positive series is bounded by 2*(1/3)^97/(97*(1-1/9)).
    assert 18*S < 8*97*3**97
    return I(z.l, z.u + 1)


LN2 = ln_ratio(2, 1)


def log2_fixed(x):
    assert x > 0
    b = 1 << (x.bit_length()-1)
    return ln_ratio(x, b)/LN2 + x.bit_length()-1-128


def lg(x):
    x = box(x)
    return I(log2_fixed(x.l).l, log2_fixed(x.u).u)
