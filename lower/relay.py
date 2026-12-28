"""Integer evaluation of the odd-position alignment under a hidden total parity."""

from collections import Counter
from functools import lru_cache
from itertools import chain, product

import crossover
import arithmetic as ar
import minority as odd
import parity_match as pm
import pricing
import quartets as qt
import pool
import soft
from arithmetic import F, S, box, down

if not __debug__:
    raise RuntimeError("Assertions required")


@lru_cache(None)
def groups(f):
    # Work in the original coordinates. Only the retained bit uses the permutation.
    labels = [[] for _ in range(32)]
    for n, m in product(range(16), repeat=2):
        left = qt.syndrome(n, (15, 3, 5, 1))
        right = qt.syndrome(m, (15, 3, 5, 1))
        prefix = qt.syndrome(n ^ m, (15, 3, 5))
        anchor = qt.parity(n)
        current = (n ^ odd.perm(m, f)) & 1
        labels[4 * prefix + 2 * anchor + current].append((left, right))
    assert all(len(items) == 8 for items in labels)
    return labels


@lru_cache(None)
def rows(f, z):
    matched = [(odd.LOCAL[d], odd.LOCAL[odd.perm(d, f) ^ (15 * z)]) for d in odd.ODD]
    hist = Counter()
    for t, u in product(range(16), repeat=2):
        pairs = [(a[t], b[u]) for a, b in matched]
        table = [
            sum(x[i] * y[j] for i, j in bucket for x, y in pairs)
            for bucket in groups(f)
        ]
        for k in range(0, 32, 4):
            hist[tuple(table[k : k + 4])] += 1
    wt = sum(n * sum(row) for row, n in hist.items())
    assert wt == odd.M**2 * (odd.PI if z else 1 - odd.PI) / 4
    assert sum(hist.values()) == 2048 and all(min(row) > 0 for row in hist)
    return hist


def sequence(hist):
    for row, n in hist.items():
        for _ in range(n):
            yield row


@lru_cache(None)
def basket(f):
    result = Counter()
    gross = box(0)
    for z, weight in enumerate((1 - odd.PI, odd.PI)):
        data = rows(f, z)
        for (a, b, x, y), n in data.items():
            result[a + b, x + y] += n
        total = qt.entropy(chain.from_iterable(sequence(data)))
        known = qt.entropy(v for a, b, x, y in sequence(data) for v in (a + b, x + y))
        gross += weight * (total - known)
    head = ar.terms((x, y, n) for (x, y), n in result.items())
    assert ar.volume(head) == odd.M**2 // 4
    return head, gross


def odd_head():
    odd.verify_labels()
    laws, quantities = zip(*(basket(f) for f in range(4)), strict=True)
    assert all(x == y for x, y, n in laws[0])
    assert laws[1] == laws[2] == laws[3]
    out = ar.terms(chain.from_iterable(laws))
    assert ar.volume(out) == odd.M**2
    full = sum(quantities, box(0)) * F(1, 4)
    for i in (0, 1):
        print("Individual parity entropy for label", i, ar.channel(laws[i])[0])
    print("Odd lower gross per pair conditional on parity", full, flush=True)
    return out, F(full.l, S)


@lru_cache(None)
def odd_fee(probe):
    values = []
    for f in range(4):
        a, b = (pm.orientation(rows(f, j), probe) for j in (0, 1))
        values.append(pricing.price(odd.PI, a, b, F())[1])
    assert values[1] == values[2] == values[3]
    return sum(values) / 4


def net(open_zero, open_one):
    assert soft.N == 4
    assert open_zero > F(".30") and open_one > F(".11")
    q = pm.bad(4)
    pair, gross = odd_head()
    local = pm.even_head(), pair
    observation = tuple(pm.power(v, 2) for v in local)
    gross_local = pm.even_gross(), gross
    costs = crossover.regrouped, odd_fee
    normal = [fn(w) for fn, w in zip(costs, local, strict=True)]
    h = [F(ar.channel(w)[0].l, S) for w in observation]
    # A designated parity is already known from the direct status answers.
    branch = [2 * (gross_local[j] - normal[j]) for j in (0, 1)]
    credits = [
        4 * opened - x for opened, x in zip((open_zero, open_one), branch, strict=True)
    ]
    assert all(0 <= u <= e for u, e in zip(credits, h, strict=True))
    print("Common error probability", box(q))
    print("Representative entropy lower endpoints", *(down(box(v)) for v in h))
    print("Lower fees with one other pair", *(box(v) for v in normal))
    print(
        "Single representative replacement credits",
        *(box(v) for v in credits),
        flush=True
    )

    @lru_cache(None)
    def additional(z, a, b, peer):
        signal = pool.degrade(ar.shared(local[z], peer), 16)
        return max(F(), 2 * (normal[z] - costs[z](signal)))

    fee = soft.primary(q, observation, credits, additional)
    total = (1 - q) * (h[0] + branch[0]) + q * (h[1] + branch[1]) - fee
    print("Net parity charge", box(fee))
    print("Budget per completion", down(box(total)), flush=True)
    return total
