"""Joint odd matched quartet experiment, using the relative minority label."""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import chain, product

import quartets as mq
import arithmetic as ar
import pricing as pub
from arithmetic import box, prob
from quartets import mass, entropy

ODD = tuple(x for x in range(16) if mq.parity(x))
M = mass(4, ODD)
P = F(M, 5648**4)
P4 = prob(4)
A1, B1 = (1 - P4) * P, P4 / 2
MATCH = (A1 * A1 + B1 * B1) / (2 * (A1 + B1))
Q = B1 * B1 / (A1 * A1 + B1 * B1)
LOCAL = {d: mq.clean((d,), (15, 3, 5, 1)) for d in ODD}
# R is the conditional probability of three errors in a quartet of odd parity.
R = F(1024**2, 4624**2 + 1024**2)
PI = 2 * R * (1 - R)


def tag(x):
    return mq.parity(x & 3) + 2 * mq.parity(x & 5)


def perm(x, f):
    order = [tag(1 << i) for i in range(4)]
    return sum(((x >> j) & 1) << order.index(g ^ f) for j, g in enumerate(order))


def verify_labels():
    for f in range(4):
        for x in range(16):
            y = perm(x, f)
            assert y.bit_count() == x.bit_count()
            assert tag(y) == tag(x) ^ (f * mq.parity(x))
        for d, e in product(ODD, repeat=2):
            assert (tag(d) ^ tag(e) == f) == (d ^ perm(e, f) in (0, 15))
    assert sum(mass(4, (d,)) ** 2 for d in ODD) == M * M * (1 - PI) / 4
    assert sum(mass(4, (d,)) * mass(4, (15 ^ d,)) for d in ODD) == M * M * PI / 4


@lru_cache(None)
def table(z):
    # Rows contain the four likelihoods for (anchor noise, retained-bit noise).
    out = []
    for t, u, h, k, j in product(range(8), range(16), range(2), range(2), range(4)):
        row = []
        for b, m in product((0, 1), repeat=2):
            value = 0
            for d in ODD:
                e = d ^ (15 * z)
                first = LOCAL[d][t ^ (15 * b)]
                second = LOCAL[e][u ^ (15 * b)]
                for i in range(8):
                    value += first[h + 2 * i] * second[k + 2 * (i ^ j ^ (4 * m))]
            row.append(value)
        assert min(row) > 0
        out.append(tuple(row))
    assert len(out) == 2048
    assert sum(map(sum, out)) == M * M * (PI if z else 1 - PI) / 4
    return tuple(out)


def observed(z, extra):
    pair = Counter()
    for a, b, c, d in table(z):
        for (x, y), n in extra.items():
            pair[x * a + y * c, x * b + y * d] += n
    return ar.channel(ar.terms((a, b, n) for (a, b), n in pair.items()))


def later(signal):
    if signal is None:
        signal = Counter({(1, 0): 1, (0, 1): 1})
    elif not signal:
        signal = Counter({(1, 1): 1})
    return pub.price(PI, observed(0, signal), observed(1, signal), F())[1]


def prepare():
    verify_labels()
    good = Counter()
    gross = box(0)
    for z in (0, 1):
        rows = table(z)
        gross += (PI if z else 1 - PI) * (
            entropy(chain.from_iterable(rows)) - entropy(map(sum, rows))
        )
        for a, b, c, d in rows:
            good[a + b, c + d] += 1
    law = ar.terms((x, y, n) for (x, y), n in good.items())
    bad = mq.head(1, 1)
    joint = mq.together(bad, bad)
    failure = ar.channel(ar.terms((x, y, n) for (x, y), n in joint.items()))
    return law, gross, failure[0]
