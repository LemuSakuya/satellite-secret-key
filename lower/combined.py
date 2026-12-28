"""Matched representatives, recycled quartets and prioritized auxiliary calls."""

from collections import Counter

import adaptive
import crossed
import minority
import parity_match as pm
import pool
import quartets as qt
import residual
from arithmetic import F, S, box, down, prob
from whole import net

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


def allocation(available, demand, savings, nominal=None):
    """Clean original groups retain actual class 1 through their original size."""
    rho = qt.Q
    if nominal is None:
        stock = Counter()
        for d in range(256):
            p = rho ** d.bit_count() * (1 - rho) ** (8 - d.bit_count())
            for group in residual.trace(d, 8)[0]:
                size = len(group)
                errors = (d & residual.blockmask(group)).bit_count()
                stock[size if not errors else 0] += p * (size - errors) * available / 8
        assert set(stock) == {0, 1, 2, 3, 4, 8}
    else:
        stock = Counter({k: available * v for k, v in nominal.items()})
        assert all(0 <= k < len(savings) and v > 0 for k, v in stock.items())
    assert sum(stock.values()) == (1 - rho) * available
    assert 10 * sum(stock.values()) > 8 * demand
    assert len(savings) == 9
    lower = {g: min(savings[1 : g + 1]) if g else min(savings) for g in stock}
    left = demand
    total = F()
    print(
        "Available B and required C frequencies", box(sum(stock.values())), box(demand)
    )
    for g in sorted(stock, key=lower.get, reverse=True):
        assigned = min(left, F(10, 8) * stock[g])
        left -= assigned
        total += assigned * lower[g]
        print(
            "Original group",
            g,
            "B supply",
            box(stock[g]),
            "C assigned",
            box(assigned),
            "saving",
            down(box(lower[g])),
        )
    assert left == 0
    print("Total mixed saving per raw triple", down(box(total)), flush=True)
    return total


def solve():
    (f0, f1), (m0, m1), lift = frequencies()
    even, odd = residual.opened(evaluate=adaptive.calculate)
    delta = qt.payoff(qt.SHIFT) - qt.payoff(F())
    even += qt.EVENT / qt.EVEN * F(delta.l, S)
    print("Open even after final shift", down(box(even)))
    print("Open odd before pooling", down(box(odd)), flush=True)
    savings = pool.variants()
    pool_gain = allocation(f0, f1, savings)
    maximum = f1 + pm.N * pm.bad(pm.N) * lift
    assert 10 * f0 * (1 - qt.Q) > 8 * maximum
    print("Maximum C frequency with recycled calls", box(maximum))
    print("Saving per eligible recycled C", down(box(min(savings))), flush=True)
    new = pm.net(pool_credit=min(savings))
    odd_pair = net(1)
    even_pair = net(0)
    pieces = (
        ("Open even", f0 * even),
        ("Open odd before pooling", f1 * odd),
        ("Prioritized mixed calls", pool_gain),
        ("Matched even", m0 * even_pair),
        ("Matched odd", m1 * odd_pair),
        ("Recycled sextets", lift * new),
    )
    for name, amount in pieces:
        print(name, "per raw triple", down(box(amount)))
    rate = sum(x for _, x in pieces)
    print("Combined lower bound", down(box(rate)))
    assert rate > F("0.0178")
    return rate


if __name__ == "__main__":
    solve()
