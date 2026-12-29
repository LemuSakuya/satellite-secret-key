"""Adaptive cancellation in the two-type status schedule for B and C."""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
import json

import arithmetic as ar
import pool
import pricing
import tail
import quartets as qt
from arithmetic import S, box, down

if not __debug__:
    raise RuntimeError("Assertions required")

ZERO = (0, 0)
BLANK = ar.BLANK
TOP = pool.TOP


def profile(plan):
    @lru_cache(None)
    def step(t, d, s):
        op, a = plan[t, d, s]
        b = t[0] - a[0], t[1] - a[1]
        w = tuple(
            pool.parity_prob(a, z) * pool.parity_prob(b, s ^ z) / pool.parity_prob(t, s)
            for z in (0, 1)
        )
        assert min(w) > 0 and sum(w) == 1
        if op == "h":
            assert sum(a) == 1 and w[1] < F(1, 2)
        return op, a, b, w

    @lru_cache(None)
    def suffix(t, d, s):
        """Original rightmost group, before any direct designations."""
        if sum(t) == 1:
            return Counter({t if s == 0 else None: F(1)})
        op, a, b, w = step(t, d, s)
        counts = Counter()
        for z in (0, 1):
            if op == "h" and z:
                counts[None] += w[z]
                continue
            for g, p in suffix(b, d if op == "d" else 0, s ^ z).items():
                end = pool.concatenate(g, a) if op == "h" else g
                counts[end] += w[z] * p
        assert sum(counts.values()) == 1
        return counts

    return step, suffix


def one(initial, plan, top=TOP, terminal=0, side=None):
    step, suffix = profile(plan)
    old = (initial, qt.odd_clean())
    fresh = (pool.degrade(initial, 128), old[1])
    before = sum(
        n * pool.price(p, ar.channel(channel))
        for n, p, channel in zip(top, pool.RATES, old, strict=True)
    )

    @lru_cache(None)
    def parity(g):
        k = 0 if g[0] else 1
        assert g[k] > 0
        if sum(g) == 1:
            return fresh[k]
        other = parity((g[0] - 1 + k, g[1] - k))
        return ar.compressed(fresh[k], other, 64)

    @lru_cache(None)
    def reward(g):
        a, b = g
        if not terminal or not a or a + b > 5:
            return F()
        if terminal in (2, 9, 10):
            if (a, b) != (1, 0):
                return F()
            view = side
            assert view is not None
        elif (a, b) == (1, 0):
            view = tail.DIRECT
        else:
            view = parity((a - 1, b))
        return a * tail.credit(view)

    singleton = reward((1, 0))

    @lru_cache(None)
    def peer(j, z, g):
        own = BLANK if z else fresh[j]
        if g is None:
            return own, F()
        other = parity(g)
        tests = ar.compressed(own, other, 128, same=True)
        # Correction uses the full additional observation at that stage.
        # A coarsening of the combined reading is sufficient for pricing.
        joined = (
            F(1)
            if z
            else F(ar.channel(ar.compressed(own, other, 128))[0].u, S)
        )
        debit = joined - F(ar.channel(other)[0].l, S)
        assert debit >= 0
        return tests, debit

    @lru_cache(None)
    def view(j, z, k, b, s):
        costs = F()
        parts = []
        for g, w in suffix(b, 0, s).items():
            law, debit = peer(j, z, pool.concatenate(k, g))
            parts.append((w, law))
            costs += w * debit
        return ar.mix(parts), costs

    @lru_cache(None)
    def plain(j, p):
        return pool.price(p, ar.channel(fresh[j]))

    @lru_cache(None)
    def visit(t, d, s, k):
        if sum(t) == 1:
            if k is None:
                return F()
            if s:
                return F(1)
            group = pool.concatenate(t, k)
            return F(ar.channel(parity(group))[0].u, S) - reward(group)
        op, a, b, w = step(t, d, s)
        if op == "d":
            return sum(
                w[z] * (visit(a, 1, z, ZERO) + visit(b, d, s ^ z, k)) for z in (0, 1)
            )
        j = a.index(1)
        direct = singleton if j == 0 else F()
        if k is None:
            fee = pricing.price(w[1], ar.channel(fresh[j]), ar.ERASED, direct)[1] if direct else plain(j, w[1])
            return fee + sum(w[z] * visit(b, 0, s ^ z, None) for z in (0, 1))
        keep = visit(b, 0, s, pool.concatenate(k, a)), 1 + visit(b, 0, s ^ 1, None)
        drop = visit(b, 0, s, k) - direct, visit(b, 0, s ^ 1, k)
        probes = [view(j, z, k, b, s ^ z) for z in (0, 1)]
        credit = [max(F(), keep[z] - drop[z] - probes[z][1]) for z in (0, 1)]
        charge = pricing.multiple(w[1], probes[0][0], probes[1][0], *credit)
        return w[0] * keep[0] + w[1] * keep[1] + charge

    after = sum(pool.parity_prob(top, s) * visit(top, 1, s, ZERO) for s in (0, 1))
    return before, after


def estimate(h):
    plans = [
        pool.schedule(data)
        for data in json.loads((pool.ROOT / "rules.json").read_text())
    ]
    sides = [BLANK, None, qt.first_clean()]
    for _ in range(2, 8):
        sides.append(ar.parity(sides[-1], sides[2]))
    assert h in range(11)
    if h >= 9:
        # Additional classes of two and three distinct aligned A readings.
        sides.append(ar.shared(sides[2], sides[2]))
        if h == 10:
            sides.append(ar.shared(sides[2], sides[9]))
    initial = qt.second_clean(sides[h])
    terminal = h if h in (1, 2, 9, 10) else 0
    before, after = one(initial, plans[int(h == 1)], terminal=terminal, side=sides[h])
    gain = (before - after) / TOP[1]

    ar.channel.cache_clear()
    ar.shared.cache_clear()
    ar.parity.cache_clear()
    return h, before, after, gain
