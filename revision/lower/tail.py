"""Selective reporting of the final discrepancy at clean B positions."""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product

import arithmetic as ar
from arithmetic import S, box, h
import pricing
import quartets as qt

Q = qt.P


@lru_cache(None)
def experiment(signal):
    # The known rows are H and A. The other row B is observed through signal.
    # Interchanging A and B gives the same law by swapping positions 1 and 2.
    tests = Counter()
    flags = Counter()
    local = [qt.clean((d,), (15, 3, 5, 1)) for d in (0, 15)]
    for t, j in product(range(16), range(4)):
        for x, y, k in signal:
            for i, z in ((x, y), (y, x)):
                u, v = local[0][t], local[1][t]
                a = u[j] * i + u[j + 4] * z
                b = u[j + 8] * i + u[j + 12] * z
                c = v[j] * i + v[j + 4] * z
                d = v[j + 8] * i + v[j + 12] * z
                assert c == d
                tests[max(a, b), min(a, b)] += k
                flags[a + b, c + d] += k
    n = sum((u + v) * c for (u, v), c in flags.items())
    assert n == (4624**4 + 1024**4) * ar.volume(signal)
    assert sum(y * k for (_, y), k in flags.items()) == Q * n
    uncertainty = sum(
        (h(F(y, x + y)) * F(k * (x + y), n) for (x, y), k in flags.items()), box(0)
    )
    return ar.posterior(tests, True), uncertainty


DIRECT = ((1, 0, 1),)


@lru_cache(None)
def credit(signal):
    current, entropy = experiment(signal)
    full, given = experiment(DIRECT)
    gross = (1 - Q) * full[0] + Q
    debit = entropy - given
    fee = pricing.price(Q, current, ar.ERASED, F())[1]
    value = gross - qt.payoff(qt.SHIFT) - debit - fee
    return max(F(), F(value.l, S))
