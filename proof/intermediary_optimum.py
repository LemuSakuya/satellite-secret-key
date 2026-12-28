"""Exact channel constants and an interval inverse hyperbolic tangent."""

from fractions import Fraction as F

from parity_lift import LN2, box, lg

if not __debug__:
    raise RuntimeError("Assertions required")

C = F(9, 25)
R = F(21, 50)
K = F(21, 68)


def atanh(x):
    x = box(x)
    return LN2 * lg((1 + x) / (1 - x)) / 2
