"""Single certificate with different joint tests on matched even and odd quartets."""

if not __debug__:
    raise RuntimeError("Assertions required")

import adaptive
import arithmetic as ar
import chain_price
import crossed
import minority
import pool
import quartets as qt
from arithmetic import F, S, down, box, prob
from residual import opened


def net(e, even_procedure=chain_price, known=None, detail=False):
    proc = minority if e else even_procedure
    size = 8 if e else 16
    q = minority.Q if e else crossed.Q
    law, gross, failure = proc.prepare()
    powers = [None, ar.group(law)]
    for _ in range(2, size + 1):
        powers.append(ar.compressed(powers[1], powers[-1], 64))
    hidden = proc.later({})
    direct = proc.later(None) if known is None else known
    if known is not None:
        assert hidden >= direct
    print("Parity", e, "gross", gross, "residual on failure", failure, flush=True)
    print("Subtree hidden and open", box(hidden), box(direct), flush=True)
    grants = [F(), max(F(), hidden - direct)]
    for g in range(2, size + 1):
        saving = hidden - proc.later(ar.coarse(powers[g - 1])) if g <= 8 else F()
        grants.append(min(grants[-1], max(F(), saving)))
        if g <= 8:
            print("Group size", g, "credit", down(box(grants[-1])), flush=True)
    fee = adaptive.calculate(q, powers, grants)
    ans = (1 - q) * (F(gross.l, S) - hidden) + q * F(failure.l, S) - fee
    print("Representative price", box(fee))
    print("Net per matched pair", down(box(ans)), flush=True)
    if detail:
        return ans, law, hidden, grants[1], fee
    return ans


def amounts(even, odd, net_even, net_odd):
    p, c = prob(4), qt.group_cost(4)
    fresh = F(2824, 10000) - 2 * (1 - p) / c
    delta = qt.payoff(qt.SHIFT) - qt.payoff(F())
    values = (even + qt.EVENT / qt.EVEN * F(delta.l, S), odd)
    print("Open even with final shift", down(box(values[0])))
    print("Open odd with pooling", down(box(values[1])))
    rate = F()
    for e, trial in enumerate((crossed, minority)):
        a, b = (1 - p) * trial.P, p / 2
        f = fresh * trial.P / 4 + a * b / (2 * c * (a + b))
        m = trial.MATCH / (2 * c)
        assert f + 2 * m * (1 - trial.Q) == F(2824, 10000) * trial.P / 4
        base = f * values[e]
        joint = m * (net_odd if e else net_even)
        print(
            "Parity",
            e,
            "open and matched contributions",
            down(box(base)),
            down(box(joint)),
        )
        rate += base + joint
    print("Combined lower bound", down(box(rate)))
    return rate


def solve():
    even, odd = opened(evaluate=adaptive.calculate)
    print("Open even before final shift", down(box(even)), flush=True)
    print("Open odd before pooling", down(box(odd)), flush=True)
    odd += pool.uniform()
    net_odd = net(1)
    net_even = net(0)
    rate = amounts(even, odd, net_even, net_odd)
    assert rate > F("0.0175")
    return rate


if __name__ == "__main__":
    solve()
