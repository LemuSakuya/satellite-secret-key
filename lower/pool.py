"""Heterogeneous B and C calls and supply bounds."""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
import json
from pathlib import Path

import arithmetic as ar
import quartets as qt
from arithmetic import S, box, prob, down
from quartets import group_cost as cost
from pricing import price as charge

ZERO = (0, 0)
RATES = qt.R, qt.T
ROOT = Path(__file__).parent


def schedule(data):
    result = {}
    for t, direct, z, label, left in data:
        t, left = tuple(t), tuple(left)
        assert len(t) == len(left) == 2 and 0 < sum(left) < sum(t)
        assert all(0 <= b <= a for a, b in zip(t, left, strict=True))
        assert direct in (0, 1) and z in (0, 1)
        assert label == "d" or (label == "h" and sum(left) == 1)
        assert (t, direct, z) not in result
        result[t, direct, z] = label, left
    return result


def concatenate(t, v):
    if t is None or v is None:
        return None
    return t[0] + v[0], t[1] + v[1]


@lru_cache(None)
def parity_prob(t, z):
    a, b = t
    return (1 + (-1) ** z * (1 - 2 * RATES[0]) ** a * (1 - 2 * RATES[1]) ** b) / 2


def collect(plan, top):
    """Expected numbers of final direct groups and the auxiliary input laws."""
    reached = set()

    @lru_cache(None)
    def split(t, initial, s):
        reached.add((t, initial, s))
        label, u = plan[t, initial, s]
        v = t[0] - u[0], t[1] - u[1]
        weights = tuple(
            parity_prob(u, z) * parity_prob(v, s ^ z) / parity_prob(t, s)
            for z in (0, 1)
        )
        assert sum(weights) == 1 and min(weights) > 0
        return label, u, v, weights

    @lru_cache(None)
    def clean(t, initial, s):
        """Only the mass of a remainder that is entirely clean."""
        if sum(t) == 1:
            return Counter() if s else Counter({t: F(1)})
        label, u, v, weights = split(t, initial, s)
        result = Counter()
        if label == "h":
            for g, p in clean(v, 0, s).items():
                result[concatenate(g, u)] += p * weights[0]
        else:
            for z in (0, 1):
                for g, p in clean(v, initial, s ^ z).items():
                    result[g] += p * weights[z]
        assert 0 <= sum(result.values()) <= 1
        return result

    groups, calls = Counter(), Counter()

    def visit(t, initial, s, prefix, weight, starts):
        if starts:
            assert initial == 1 and prefix == ZERO
            missing = F(1)
            for g, p in clean(t, initial, s).items():
                groups[g] += weight * p
                missing -= p
            groups[None] += weight * missing
        if sum(t) == 1:
            return
        label, u, v, weights = split(t, initial, s)
        if label == "h":
            laws = []
            for z in (0, 1):
                law, missing = Counter(), F(1)
                if prefix is not None:
                    for g, p in clean(v, 0, s ^ z).items():
                        law[concatenate(g, prefix)] += p
                        missing -= p
                if missing:
                    law[ZERO] += missing
                assert sum(law.values()) == 1 and min(law.values()) > 0
                laws.append(tuple(sorted(law.items())))
                after = concatenate(prefix, u) if not z else None
                visit(v, 0, s ^ z, after, weight * weights[z], False)
            assert 0 < weights[1] < F(1, 2)
            calls[(u.index(1), weights[1], *laws)] += weight
        else:
            for z in (0, 1):
                visit(u, 1, z, ZERO, weight * weights[z], True)
                visit(v, initial, s ^ z, prefix, weight * weights[z], False)

    for s in (0, 1):
        visit(top, 1, s, ZERO, parity_prob(top, s), True)
    assert reached == set(plan)
    assert sum(groups.values()) + sum(calls.values()) == sum(top)
    return groups, calls


def basic(known):
    return qt.second_clean(None if known else ar.BLANK), qt.odd_clean()


def price(p, x, y=ar.ERASED):
    return charge(p, x, y, F())[1]


TOP = (8, 10)


def degrade(law, bins):
    """Keep only a reliability interval and a maximum likelihood guess."""
    rows = [[0, 0] for _ in range(bins)]
    for x, y, n in law:
        assert x >= y > 0 and n > 0
        j = (x - y) * bins // (x + y)
        rows[j][0] += x * n
        rows[j][1] += y * n
    result = ar.terms((a, b, 1) for a, b in rows if a)
    assert ar.volume(result) == ar.volume(law)
    return result


def price_variant(initial, profile):
    groups, calls = profile
    source = (initial, basic(0)[1])
    channels = (degrade(initial, 128), source[1])

    @lru_cache(None)
    def parity(g):
        j = 0 if g[0] else 1
        assert g[j] > 0
        if sum(g) == 1:
            return channels[j]
        right = parity((g[0] - 1 + j, g[1] - j))
        return degrade(ar.parity(channels[j], right), 64)

    @lru_cache(None)
    def peer(j, z, g):
        own = ar.BLANK if z else channels[j]
        if g == ZERO:
            return own
        return degrade(ar.shared(own, parity(g)), 128)

    before = sum(
        n * price(p, ar.channel(h)) for n, p, h in zip(TOP, RATES, source, strict=True)
    )
    direct = sum(
        w * (1 if g is None else F(ar.channel(parity(g))[0].u, S))
        for g, w in groups.items()
    )
    aux = F()
    for (j, p, a, b), freq in calls.items():
        pair = [
            ar.mix([(w, peer(j, z, g)) for g, w in law]) for z, law in enumerate((a, b))
        ]
        aux += freq * price(p, *pair)
    return before, direct, aux


def counts():
    p, c = prob(4), cost(4)
    fresh = F(2824, 10000) - 2 * (1 - p) / c
    a, b = (1 - p) * qt.EVEN, p / 2
    even = fresh * qt.EVEN / 4 + a * b / ((a + b) * 2 * c)
    available = (1 - qt.Q) * even
    demand = F(2824, 10000) * (1 - qt.EVEN) / 4
    assert available * TOP[1] > demand * TOP[0]
    print("Minimum B supply per raw triple", box(available))
    print("Maximum C demand per raw triple", box(demand))
    return available, demand


def variants():
    data = json.loads((ROOT / "rules.json").read_text())
    policies = [collect(schedule(rows), TOP) for rows in data]
    assert len(policies) == 2
    candidates = []
    powers = [None, qt.first_clean()]
    for _ in range(2, 8):
        powers.append(ar.parity(powers[-1], powers[1]))
    sides = [ar.BLANK, None] + powers[1:]
    old = []
    for g, side in enumerate(sides):
        init = qt.second_clean(side)
        before, direct, aux = price_variant(init, policies[int(g == 1)])
        old.append(before)
        saved = (before - direct - aux) / TOP[1]
        assert saved > F(3, 1000)
        candidates.append(saved)
        print("Class", g, "separate", box(before))
        print("Direct", box(direct), "auxiliary", box(aux))
        print("Saving per odd quartet in class", g, down(box(saved)), flush=True)
        ar.shared.cache_clear()
        ar.parity.cache_clear()
        ar.channel.cache_clear()
    assert old[0] >= old[-1] and all(x <= y for x, y in zip(old[1:], old[2:]))
    return candidates


def uniform():
    counts()
    candidates = variants()
    print("Minimum saving per open odd quartet at least", down(box(min(candidates))))
    return min(candidates)
