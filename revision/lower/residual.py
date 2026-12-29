"""Residual partitions for individual quartets and for paired representatives."""

from bisect import bisect_right
from collections import Counter, defaultdict
from fractions import Fraction as F

import arithmetic as ar
import quartets as qt
from arithmetic import (
    S,
    box,
    down,
    prob,
    ERASED,
    BLANK,
    channel,
    terms,
    parity,
    shared,
    mix,
)
from pricing import price
from quartets import EVEN, Q, R, T

N = 8
CUBES = [k**3 for k in range(257)]
assert ar.GRID == [1 - F(k, 1 << 24) for k in reversed(CUBES)]


def fee(p, obs):
    return price(p, obs, ERASED, F())[1]


def prices(powers):
    direct = price(R, channel(qt.second_clean()), ERASED, F())[1]
    later = [direct]
    for j in range(1, N):
        c = price(R, channel(qt.second_clean(powers[j])), ERASED, F())[1]
        later.append(c)
    base = price(R, channel(qt.second_clean(BLANK)), ERASED, F())[1]
    assert all(F() <= a <= base for a in later)
    credits = [F()] + [base - a for a in later]
    assert all(credits[j] >= credits[j + 1] for j in range(1, N))
    return base, credits


def trace(d, n=N):
    """Return the final partition and the addressed singletons."""

    def descend(block, direct, prefix):
        m = len(block)
        z = (d & blockmask(block)).bit_count() % 2
        if m == 1:
            return ([block], (), []) if direct else ([], block, [])
        key = prefix + ((m, direct, z),)
        if z == 0:
            i = block[0]
            left = (d >> i) & 1
            groups, remainder, calls = descend(block[1:], False, key + (left,))
            rest = (i,) + remainder
            cases = [(key, i, left)] + calls
            if direct:
                return groups + [rest], (), cases
            return groups, rest, cases
        head, tail = block[: m // 2], block[m // 2 :]
        flag = (d & blockmask(head)).bit_count() % 2
        a, h, ac = descend(head, True, key + (flag, 0))
        b, rest, bc = descend(tail, direct, key + (flag, 1))
        assert not h
        return a + b, rest, ac + bc

    groups, rest, calls = descend(tuple(range(n)), True, ())
    assert not rest and sorted(sum(groups, ())) == list(range(n))
    assert len(groups) + len(calls) == n
    assert len({key for key, i, b in calls}) == len(calls)
    for group in groups:
        assert sum(i in group for key, i, b in calls) + 1 == len(group)
    return groups, calls


def blockmask(group):
    return sum(1 << i for i in group)


def marginal(credits):
    """Per newly exposed clean position in a previously clean group."""
    out = [F(), F()]
    for g in range(2, len(credits)):
        out.append(
            min(
                (u * credits[1] + (g - u) * credits[g - u] - g * credits[g]) / u
                for u in range(1, g)
            )
        )
    return out


def choices(q, powers, credits, N=N, verbose=False):
    direct = F()
    slots = defaultdict(Counter)
    grants = marginal(credits)
    total = F()
    for d in range(1 << N):
        w = q ** d.bit_count() * (1 - q) ** (N - d.bit_count())
        total += w
        groups, calls = trace(d, N)
        for group in groups:
            g = len(group)
            e = (d & blockmask(group)).bit_count()
            direct += w * (1 if e else F(channel(powers[g])[0].u, S) - g * credits[g])
            for key, i, z in calls:
                if i in group:
                    slots[key][z, g if e == z else 0] += w
    assert total == 1
    amounts = Counter()
    for hist in slots.values():
        prob = sum(hist.values())
        tag = tuple(sorted((i, g, v / prob) for (i, g), v in hist.items()))
        amounts[tag] += prob
    if verbose:
        print(
            "Singleton addresses and distinct laws",
            len(slots),
            len(amounts),
            flush=True,
        )
    cost = F()
    for idx, (tag, freq) in enumerate(sorted(amounts.items())):
        p = sum(v for i, g, v in tag if i == 1)
        assert 0 < p < F(1, 2)
        credit = sum(
            v * (grants[g] if g else credits[1]) for i, g, v in tag if not i
        ) / (1 - p)
        wt = []
        for i in (0, 1):
            own = BLANK if i else powers[1]
            members = []
            for j, g, v in tag:
                if i != j:
                    continue
                assert g != 1
                members.append((v, shared(own, powers[g - 1]) if g else own))
            wt.append(mix(members))
        fee = price(p, wt[0], wt[1], credit)[1]
        cost += freq * fee
        if verbose:
            print(
                "Queue",
                idx,
                "frequency",
                down(box(freq)),
                "conditional cost",
                box(fee),
                flush=True,
            )
    if verbose:
        print("Net primary disclosure bound per position", box(direct / N))
    if verbose:
        print("Net auxiliary cost bound per position", box(cost / N))
    return (direct + cost) / N


def price5(raw, side):
    """Sum the likelihood bins directly, avoiding reduction of very large ratios."""
    if side is None:
        return fee(
            R,
            channel(
                terms(
                    (x, y, c)
                    for (a, b, d, e), c in raw.items()
                    for x, y in ((a, b), (d, e))
                )
            ),
        )
    bins = [[0, 0] for _ in CUBES]
    for (a, b, c, d), n in raw.items():
        for x, y, m in side:
            w = n * m
            for u, v in ((x, y), (y, x)):
                z, t = a * u + c * v, b * u + d * v
                if t > z:
                    z, t = t, z
                k = (t << 25) // (z + t)
                j = max(1, 257 - bisect_right(CUBES, k))
                bins[j][0] += z * w
                bins[j][1] += t * w
    hist = Counter((x, y) for x, y in bins if x)
    return fee(R, ar.posterior(hist, True))


def opened(evaluate=choices):
    powers = [None, qt.first_clean()]
    for _ in range(2, N + 1):
        powers.append(parity(powers[-1], powers[1]))
    second, credits = prices(powers)
    first = evaluate(Q, powers, credits)
    return qt.gross(0) - first - (1 - Q) * second, qt.gross(1) - fee(
        T, channel(qt.odd_clean())
    )


def hidden(e, other, evaluate=choices):
    if e:
        return qt.gross(1) - fee(T, channel(qt.odd_clean(other)))
    powers = [None, ar.group(qt.first_clean(other))]
    for _ in range(2, N + 1):
        powers.append(ar.group(parity(powers[1], powers[-1])))
    raw = qt.joint(other)
    base = price5(raw, BLANK)
    credits = [F()] + [max(F(), base - price5(raw, law)) for law in powers[:-1]]
    for j in range(2, len(credits)):
        credits[j] = min(credits[j], credits[j - 1])
    first = evaluate(Q, powers, credits)
    return qt.gross(0) - (1 - Q) * base - first


def matched(e, value, evaluate=choices):
    size = 5 if e else 12
    p = prob(4)
    a, b = (1 - p) * (1 - EVEN if e else EVEN), p / 2
    q = b * b / (a * a + b * b)
    frequency = (a * a + b * b) / (2 * (a + b))
    left, right = qt.head(e, 0), qt.head(e, 1)
    good, bad = qt.together(left, left), qt.together(right, right)
    law = terms((x, y, w) for (x, y), w in good.items())
    w0 = channel(law)
    w1 = channel(terms((x, y, w) for (x, y), w in bad.items()))
    powers = [None, ar.group(law)]
    for _ in range(2, size + 1):
        powers.append(ar.group(parity(powers[1], powers[-1])))
    initial = hidden(e, left, evaluate)
    credits = [F(), 2 * (value - initial)]
    print("Parity", e, "hidden payoff", down(box(initial)), flush=True)
    for g in range(2, size + 1):
        if g > 8:
            credits.append(F())
        else:
            gain = (
                hidden(e, qt.together(left, ar.coarse(powers[g - 1])), evaluate)
                - initial
            )
            credits.append(min(credits[-1], max(F(), 2 * gain)))
        print("Group size", g, "credit", down(box(credits[-1])), flush=True)
    net = evaluate(q, powers, credits, N=size)
    extra = (1 - q) * (F(w0[0].l, S) - credits[1]) + q * F(w1[0].l, S) - net
    print("Representative price", box(net))
    print("Extra yield per fusion", down(box(extra)), flush=True)
    return frequency * extra
