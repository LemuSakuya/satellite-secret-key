"""Charge each endpoint of the crossed tree, retaining both kinds of designation."""

from collections import Counter
from functools import lru_cache

import arithmetic as ar
import crossed as ex
import pricing as pub
from arithmetic import F, box


@lru_cache(None)
def pairs(D, row, prior, with_signal):
    data = Counter()
    for L, checks, tests in ex.FINAL:
        if not set(L).issubset(D):
            assert set(L).isdisjoint(D)
            continue
        assert row in tests and set(prior) <= set(tests)
        projection = checks + prior + (row,)
        if with_signal:
            projection += (ex.A,)
        for vec in ex.project(L, projection):
            width = 4 if with_signal else 2
            m = len(vec) // width
            for j in range(m):
                data[tuple(vec[j::m])] += 1
    assert sum(sum(v) * n for v, n in data.items()) == ex.weight(D)
    return data


def observation(D, row, prior, signal):
    if not signal:
        return ex.observation(D, row, prior)
    data = pairs(D, row, prior, True)
    return ar.channel(
        ar.terms(
            (x * a + y * c, x * b + y * d, n * f)
            for (a, b, c, d), n in data.items()
            for (x, y), f in signal.items()
        )
    )


def later(signal):
    # None for a known representative. The empty map has no probe.
    prior = (ex.A,) if signal is None else ()

    @lru_cache(None)
    def visit(node, D, known):
        if node is None:
            return F()
        w, left, right = node
        L, R = ex.group(w, D)
        p = F(ex.weight(R), ex.weight(D))
        a = visit(left, L, known)
        b = visit(right, R, known)
        base = (1 - p) * a + p * b
        if w == 15:
            return base
        x = observation(L, w, known, signal)
        y = observation(R, w, known, signal)
        more = known + (w,)
        c = max(F(), a - visit(left, L, more))
        d = max(F(), b - visit(right, R, more))
        return base + pub.multiple(p, x, y, c, d)

    return visit(ex.TREE, ex.ALL, prior)


def prepare():
    good = pairs(ex.ALL, ex.A, (), False)
    law = ar.terms((a, b, c) for (a, b), c in good.items())
    return law, ex.gross(), box(1)
