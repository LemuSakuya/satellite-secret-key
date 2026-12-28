"""Independent lower continuations on publicly recovered representatives."""

from itertools import chain

import crossed as ex
import minority as mi
import quartets as qt
import whole
import crossover

from arithmetic import F, S, box


def gross(e):
    if e:
        result = box(0)
        for z, w in enumerate((1 - mi.PI, mi.PI)):
            table = mi.table(z)
            before = qt.entropy(chain.from_iterable(table))
            after = qt.entropy(t for a, b, c, d in table for t in (a + b, c + d))
            result += w * (before - after)
        return result
    total = box(0)
    for D, H, G in ex.FINAL:
        val = ex.entropy(D, H + G) - ex.entropy(D, H + (ex.A,))
        if D == (0,):
            val += 2 * qt.payoff(qt.SHIFT)
        total += F(ex.weight(D), ex.M**2) * val
    return total


def effective(e, budget):
    pre = gross(e)
    print("Conditional gross with public representative", e, pre)
    known = F(pre.u, S) - 2 * budget
    print("Equivalent continuation fee", e, box(known))
    return known


def matched(e, budget):
    return whole.net(e, crossover, effective(e, budget))
