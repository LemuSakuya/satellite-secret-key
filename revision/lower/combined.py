"""Matched representatives, recycled quartets and prioritized auxiliary calls."""

import crossed
import minority
import parity_match as pm
import quartets as qt
from arithmetic import F, box, down, prob

if not __debug__:
    raise RuntimeError("Assertions required")


def frequencies(size=pm.N):
    p, c = prob(4), qt.group_cost(4)
    fresh = pm.FRESH
    lifted = fresh / (4 * pm.demand(size))
    assert pm.P == crossed.P == qt.EVEN and minority.P == 1 - qt.EVEN
    opened, matched = [], []
    for e, trial in enumerate((crossed, minority)):
        a, b = (1 - p) * trial.P, p / 2
        completed = pm.bad(size) if e else 1 - pm.bad(size)
        used = size * lifted * completed
        assert fresh * trial.P / 4 > used
        f = fresh * trial.P / 4 - used + a * b / (2 * c * (a + b))
        m = trial.MATCH / (2 * c)
        assert f + used + 2 * m * (1 - trial.Q) == F(2824, 10000) * trial.P / 4
        opened.append(f)
        matched.append(m)
    print("Open good frequencies", *(box(x) for x in opened))
    print("Matched frequencies", *(box(x) for x in matched))
    print("Recycled completions per raw triple", box(lifted), flush=True)
    return opened, matched, lifted


def allocation(available, demand, savings, nominal):
    """Reserve a fraction of each initial witness class before designations."""
    stock = {k: available * v for k, v in nominal.items()}
    assert all(0 <= k < len(savings) and v > 0 for k, v in stock.items())
    assert sum(stock.values()) == (1 - qt.Q) * available
    assert 10 * sum(stock.values()) > 8 * demand
    assert len(savings) == 9
    lower = {g: min(savings[1 : g + 1]) if g else min(savings) for g in stock}
    left = demand
    total = F()
    fractions = {}
    print(
        "Available B and required C frequencies", box(sum(stock.values())), box(demand)
    )
    for g in sorted(stock, key=lower.get, reverse=True):
        assigned = min(left, F(5, 4) * stock[g])
        fractions[g] = F(4, 5) * assigned / stock[g]
        left -= assigned
        total += assigned * lower[g]
        print("Original group", g, "B supply", box(stock[g]), "C assigned", box(assigned),
              "fraction", box(fractions[g]), "worst saving", down(box(lower[g])))
    assert left == 0
    assert all(0 <= a <= 1 for a in fractions.values())
    assert F(5, 4) * sum(stock[g] * fractions[g] for g in stock) == demand
    print("Mixed saving using initial classes only", down(box(total)), flush=True)
    return fractions, total
