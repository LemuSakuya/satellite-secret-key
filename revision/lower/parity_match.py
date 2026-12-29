"""Second matching on ordinary quartets using their total parity."""

from collections import Counter
from functools import lru_cache
from itertools import chain, product

import arithmetic as ar
import crossed as cr
import pricing as pub
import quartets as qt
from arithmetic import F, S, box, prob

if not __debug__:
    raise RuntimeError("Assertions required")

P = cr.P
A = cr.A
N = 6
J = qt.T
FRESH = F(2824, 10000) - 2 * (1 - prob(4)) / qt.group_cost(4)


def bad(n):
    return (1 - P) ** n / (P**n + (1 - P) ** n)


@lru_cache(None)
def demand(n):
    if n == 1:
        return F(1)
    a = 2 if n == 6 else n // 2
    b = n - a
    chance = bad(a) * bad(b) + (1 - bad(a)) * (1 - bad(b))
    assert bad(n) == bad(a) * bad(b) / chance
    return (demand(a) + demand(b)) / chance


@lru_cache(None)
def noise(D):
    # The hidden representative is now the parity of each four-position word.
    W = cr.W
    out = []
    for t, s, j in product(range(16), range(16), range(2)):
        row = []
        for h, k in product(range(2), range(16)):
            row.append(
                sum(
                    W[d & 3][t][h + 2 * (k & 3)] * W[d >> 2][s][(j ^ h) + 2 * (k >> 2)]
                    for d in D
                )
            )
        out.append(row)
    assert len(out) == 512 and all(len(row) == 32 and min(row) > 0 for row in out)
    assert sum(map(sum, out)) == cr.weight(D)
    return out


def project(D, rows):
    ids = cr.labels(rows)
    for vec in noise(D):
        out = [0] * (1 << len(rows))
        for i, x in zip(ids, vec, strict=True):
            out[i] += x
        yield out


def entropy(D, rows):
    return qt.entropy(chain.from_iterable(project(D, rows)))


@lru_cache(None)
def even_gross():
    value = box(0)
    for D, direct, tests in cr.FINAL:
        leaf = entropy(D, direct + tests) - entropy(D, direct + (A,))
        if D == (0,):
            leaf += 2 * qt.payoff(qt.SHIFT)
        value += F(cr.weight(D), cr.M**2) * leaf
    return F(value.l, S)


@lru_cache(None)
def even_head():
    hist = Counter()
    for D, direct, tests in cr.FINAL:
        width = 1 << len(direct)
        for row in project(D, direct + (A,)):
            hist.update(zip(row[:width], row[width:], strict=True))
    channel = ar.terms((a, b, n) for (a, b), n in hist.items())
    assert ar.volume(channel) == cr.M**2
    return channel


def orientation(hist, probe):
    """Observer at a test with a separate reading of the representative."""
    result = Counter()
    for (a, b, x, y), n in hist.items():
        if probe is None:
            result[max(a, b), min(a, b)] += n
            result[max(x, y), min(x, y)] += n
            continue
        for u, v, c in probe:
            for i, j in ((u, v), (v, u)):
                left, right = a * i + x * j, b * i + y * j
                result[max(left, right), min(left, right)] += c * n
    return ar.posterior(result, True)


@lru_cache(None)
def even_pairs(D, w, known):
    hist = Counter()
    for L, direct, tests in cr.FINAL:
        if not set(L).issubset(D):
            assert set(L).isdisjoint(D)
            continue
        assert w in tests and set(known) <= set(tests)
        for vec in project(L, direct + known + (w, A)):
            width = len(vec) // 4
            for i in range(width):
                hist[tuple(vec[i::width])] += 1
    assert sum(sum(row) * amt for row, amt in hist.items()) == cr.weight(D)
    return hist


def even_cost(probe):
    @lru_cache(None)
    def walk(tree, D, known=()):
        if tree is None:
            return F()
        w, first, second = tree
        left, right = cr.group(w, D)
        q = F(cr.weight(right), cr.weight(D))
        a, b = walk(first, left, known), walk(second, right, known)
        amount = (1 - q) * a + q * b
        if w == 15:
            return amount
        x, y = [
            orientation(even_pairs(group, w, known), probe) for group in (left, right)
        ]
        credit = max(F(), a - walk(first, left, known + (w,)))
        failure = max(F(), b - walk(second, right, known + (w,)))
        return amount + pub.multiple(q, x, y, credit, failure)

    return walk(cr.TREE, cr.ALL)


@lru_cache(None)
def odd_local():
    # Index the noise table by (first coordinate, total parity).
    hist = Counter()
    for t, s in product((0, 1), repeat=2):
        row = tuple(
            qt.TABLE[0][u + 2 * t] * qt.TABLE[0][(u ^ v) + 2 * s]
            for v, u in product((0, 1), repeat=2)
        )
        hist[row] += 1
    assert sum(sum(row) * n for row, n in hist.items()) == 4624**2
    parity = ar.terms((a + b, x + y, n) for (a, b, x, y), n in hist.items())
    num, den = ((1 - J) / 2).as_integer_ratio()
    head = ar.terms(
        [(a, b, 2 * num * n) for a, b, n in parity]
        + [(1, 1, (den - num) * ar.volume(parity))]
    )
    return hist, head


def odd_cost(probe):
    channel = orientation(odd_local()[0], probe)
    return pub.price(J, channel, ar.ERASED, F())[1]


@lru_cache(None)
def power(channel, n):
    if n == 0:
        return ar.BLANK
    if n == 1:
        return channel
    return ar.shared(power(channel, n - 1), channel)


def net(n=N, pool_credit=F()):
    assert n == 6
    m = n // 2
    q = bad(n)
    good = even_head()
    fail = odd_local()[1]
    w0 = ar.channel(power(good, m))
    w1 = ar.channel(power(fail, n))
    print("Ordinary input quartets per completion", box(demand(n)))
    print("Common parity error probability", box(q))
    print("Parity entropies", w0[0], w1[0], flush=True)
    hidden = even_cost(power(good, m - 1))
    known = even_cost(None)
    print("Even gross per pair", box(even_gross()))
    print("Even fees with peers and known parity", box(hidden), box(known), flush=True)
    public = odd_cost(None)
    peer = odd_cost(power(fail, n - 1))
    print("Odd gross per quartet", box(qt.gross(1)))
    print("Odd fees with peers and known parity", box(peer), box(public), flush=True)
    credit0 = max(F(), m * (hidden - known))
    # On an odd completion half the tested positions immediately have
    # public pair parity. A marked upper value makes the rest eligible.
    assert 0 <= pool_credit < public
    credit1 = max(F(), m * (peer - public + pool_credit))
    fee = pub.multiple(q, w0, w1, credit0, credit1)
    even = F(w0[0].l, S) + m * (even_gross() - hidden)
    odd = F(w1[0].l, S) + n * (qt.gross(1) - (public + peer - pool_credit) / 2)
    result = (1 - q) * even + q * odd - fee
    print("Parity price", box(fee))
    print("Budget per completion", box(result), flush=True)
    return result


if __name__ == "__main__":
    net()
