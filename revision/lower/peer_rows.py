"""Crossed lower tests with additional pair observations and direct credits."""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
import adaptive
import arithmetic as ar
import chain_price as cp
import crossed as ex
import parity_match as pm
import pool
import pricing as pub

if not __debug__:
    raise RuntimeError("Assertions required")


def orientations(probe):
    if probe is None:
        return ((1, 0, 1), (0, 1, 1))
    return tuple((a, b, n) for x, y, n in probe for a, b in ((x, y), (y, x)))


def fold(table, probe):
    result = Counter()
    choices = orientations(probe)
    for (a, b, x, y), n in table.items():
        for i, j, c in choices:
            left, right = a * i + x * j, b * i + y * j
            result[max(left, right), min(left, right)] += n * c
    return ar.terms((a, b, n) for (a, b), n in result.items())


@lru_cache(None)
def triples(D, row, known, recycle):
    """Keep row, representative and row 5 in least significant order."""
    project = pm.project if recycle else ex.project
    hist = Counter()
    for L, checks, tests in ex.FINAL:
        if set(L).isdisjoint(D):
            continue
        assert set(L) <= set(D) and set(known + (row, 16, 5)) <= set(tests)
        assert 5 not in known and row != 5
        for v in project(L, checks + known + (row, 16, 5)):
            width = len(v) // 8
            for j in range(width):
                hist[tuple(v[j::width])] += 1
    assert sum(n * sum(v) for v, n in hist.items()) == ex.weight(D)
    return hist


def double(table, representative, row5):
    """Average over the representative before applying the row-5 reading."""
    hist = Counter()
    options = orientations(representative)
    for values, n in table.items():
        a, b, c, d, e, f, g, h = values
        for x, y, k in options:
            hist[x * a + y * c, x * b + y * d, x * e + y * g, x * f + y * h] += n * k
    return fold(hist, row5)


def quote(probe, recycle, partner, alternatives):
    pairs = (
        pm.even_pairs if recycle else lambda g, w, prior: cp.pairs(g, w, prior, True)
    )
    secondary = None if probe is None else pool.degrade(probe, 16)

    @lru_cache(None)
    def visit(node, D, prior, extra=None):
        if node is None:
            return F()
        row, left, right = node
        L, R = ex.group(row, D)
        p = F(ex.weight(R), ex.weight(D))
        A = visit(left, L, prior, extra)
        B = visit(right, R, prior, extra)
        base = (1 - p) * A + p * B
        if row == 15:
            return base
        if extra is None:
            laws = [fold(pairs(g, row, prior), probe) for g in (L, R)]
        else:
            laws = [
                double(triples(g, row, prior, recycle), secondary, extra)
                for g in (L, R)
            ]
        more = prior + (row,)
        c = max(F(), A - visit(left, L, more, extra))
        d = max(F(), B - visit(right, R, more, extra))
        if row == 5:
            assert not prior and extra is None

            def peer_cost2(available):
                signal = pool.degrade(available, 8)
                return max(F(), A - visit(left, L, (), signal))

            other = peer_cost2(ar.group(partner))
            self_credit = peer_cost2(ar.group(laws[0]))

            # Every row 5 is assigned to a joint packet. The packet only
            # uses the grouped laws, so do not transfer the Cartesian table.
            grouped = tuple(ar.group(law) for law in laws)
            assert all(ar.group(law) == law for law in grouped)
            return base, (p, grouped, (c, d)), other, self_credit
        x, y = [ar.channel(v) for v in laws]
        cost = pub.multiple(p, x, y, c, d)
        if row == 10 and not prior:
            assert d == 0
            powers = [None, ar.group(laws[0])]
            for _ in range(2, 9):
                powers.append(ar.compressed(powers[1], powers[-1], 64))
            cost = min(cost, adaptive.calculate(p, powers, [F(), c] + [F()] * 7))
        if row == 10:
            # This alternative uses only the mandatory representative
            # observations. Extra peer information may be discarded.
            from tenth import option

            cost = min(cost, option(p, recycle, prior, c, d, alternatives))
        return base + cost

    return visit(ex.TREE, ex.ALL, ())


def basic_clean(probe, recycle):
    group = ex.group(5, ex.ALL)[0]
    table = pm.even_pairs(group, 5, ()) if recycle else cp.pairs(group, 5, (), True)
    return fold(table, probe)
