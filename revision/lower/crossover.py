"""Apply adaptive updates to the crossed comparison before the later tests."""

from collections import Counter
from functools import lru_cache
from fractions import Fraction as F

import arithmetic as ar
import adaptive
import chain_price as cp
import crossed as ex
import parity_match as pm
import pricing as pub
import soft


def folded(table, probe):
    result = Counter()
    for (a, b, x, y), n in table.items():
        if probe is None:
            result[max(a, b), min(a, b)] += n
            result[max(x, y), min(x, y)] += n
        else:
            for u, v, c in probe:
                for i, j in ((u, v), (v, u)):
                    left, right = a * i + x * j, b * i + y * j
                    result[max(left, right), min(left, right)] += n * c
    return ar.terms((a, b, n) for (a, b), n in result.items())


def empty(*args):
    return F()


def calculate(probe, recycle):
    @lru_cache(None)
    def visit(node, D, prior):
        if node is None:
            return F()
        w, left, right = node
        L, R = ex.group(w, D)
        p = F(ex.weight(R), ex.weight(D))
        A = visit(left, L, prior)
        B = visit(right, R, prior)
        base = (1 - p) * A + p * B
        if w == 15:
            return base
        data = tuple(
            pm.even_pairs(g, w, prior) if recycle else cp.pairs(g, w, prior, True)
            for g in (L, R)
        )
        laws = [folded(k, probe) for k in data]
        x, y = (ar.channel(z) for z in laws)
        more = prior + (w,)
        c = max(F(), A - visit(left, L, more))
        d = max(F(), B - visit(right, R, more))
        fee = pub.multiple(p, x, y, c, d)
        if w == 5:
            fee2 = soft.primary(p, laws, (c, d), empty)
            fee = min(fee, fee2)
        if w == 10 and not prior:
            assert d == 0
            powers = [None, ar.group(laws[0])]
            for j in range(2, 9):
                powers.append(ar.group(ar.parity(powers[1], powers[-1])))
            fee2 = adaptive.calculate(p, powers, [F(), c] + [F()] * 7)
            fee = min(fee, fee2)
        return base + fee

    return visit(ex.TREE, ex.ALL, ())


prepare = cp.prepare


def later(signal):
    if signal is None:
        probe = None
    elif not signal:
        probe = ar.BLANK
    else:
        probe = ar.terms((x, y, w) for (x, y), w in signal.items())
    return calculate(probe, False)


def regrouped(signal):
    return calculate(signal, True)
