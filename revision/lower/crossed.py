"""A joint tree on two even quartets. Integer and interval verification."""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import chain, product


import arithmetic as ar
import pricing as pub
import quartets as final_bit
from arithmetic import down, S, box, prob
from quartets import mass, clean

if not __debug__:
    raise RuntimeError("Assertions required")


EVEN = tuple(x for x in range(16) if x.bit_count() % 2 == 0)
M = mass(4, EVEN)
P = F(M, 5648**4)
P4 = prob(4)
A0 = (1 - P4) * P
B0 = P4 / 2
MATCH = (A0 * A0 + B0 * B0) / (2 * (A0 + B0))
Q = B0 * B0 / (A0 * A0 + B0 * B0)
A = 16
TREE = (
    5,
    (1, (10, (2, None, None), None), None),
    (15, (3, None, None), (8, None, None)),
)


def bit(x, row):
    return (x & row).bit_count() % 2


def local(d):
    return bit(d, 3) + 2 * bit(d, 5)


CATEGORIES = [tuple(x for x in EVEN if local(x) == i) for i in range(4)]
MASS = tuple(mass(4, event) for event in CATEGORIES)
W = tuple(clean(event, (15, 3, 5)) for event in CATEGORIES)
assert CATEGORIES == [(0, 15), (5, 10), (3, 12), (6, 9)]
assert all(sum(map(sum, w)) == t for w, t in zip(W, MASS, strict=True))


def weight(D):
    return sum(MASS[d & 3] * MASS[d >> 2] for d in D)


def group(row, D):
    return tuple(d for d in D if not bit(d, row)), tuple(d for d in D if bit(d, row))


@lru_cache(None)
def noise(D):
    """Rows indexed by the seven relative ties and the two initial syndromes."""
    out = []
    for u, v, i, j in product(range(8), range(16), range(2), range(2)):
        row = []
        for b in (0, 1):
            t, s = u ^ (15 * b), v ^ (15 * b)
            for k in range(16):
                row.append(
                    sum(
                        W[d & 3][t][i + 2 * (k & 3)] * W[d >> 2][s][j + 2 * (k >> 2)]
                        for d in D
                    )
                )
        out.append(row)
    assert len(out) == 512 and all(len(row) == 32 and min(row) > 0 for row in out)
    assert sum(map(sum, out)) == weight(D)
    return out


@lru_cache(None)
def labels(rows):
    ids = tuple(sum(bit(i, row) << j for j, row in enumerate(rows)) for i in range(32))
    assert len(set(ids)) == 1 << len(rows)
    return ids


def project(D, rows):
    ids = labels(rows)
    for vec in noise(D):
        out = [0] * (1 << len(rows))
        for i, x in zip(ids, vec, strict=True):
            out[i] += x
        yield out


def entropy(D, rows):
    return final_bit.entropy(chain.from_iterable(project(D, rows)))


def leaves(tree, D, checks=(), tests=(A,)):
    if tree is None:
        assert len(D) * 2 ** (len(tests) + len(checks)) == 32
        labels(tests + checks)
        assert all(len({bit(d, w) for d in D}) == 1 for w in tests + checks)
        yield D, checks, tests
        return
    row, left, right = tree
    if row == 15:
        checks += (row,)
    else:
        tests += (row,)
    for arg, child in zip(group(row, D), (left, right), strict=True):
        assert 2 * len(arg) == len(D)
        yield from leaves(child, arg, checks, tests)


ALL = tuple(range(16))
FINAL = tuple(leaves(TREE, ALL))
assert {d for D, _, _ in FINAL for d in D} == set(ALL)
assert sum(weight(D) for D, _, _ in FINAL) == M * M


@lru_cache(None)
def observation(D, row, prior):
    hist = Counter()
    for L, checks, tests in FINAL:
        if not set(L).issubset(D):
            assert set(L).isdisjoint(D)
            continue
        assert row in tests and set(prior) <= set(tests)
        for vec in project(L, checks + prior + (row,)):
            m = len(vec) // 2
            for x, y in zip(vec[:m], vec[m:], strict=True):
                hist[max(x, y), min(x, y)] += 1
    assert sum((a + b) * n for (a, b), n in hist.items()) == weight(D)
    return ar.posterior(hist, True)


@lru_cache(None)
def subtree(tree, D, prior=()):
    if tree is None:
        return F()
    row, left, right = tree
    L, R = group(row, D)
    p = F(weight(R), weight(D))
    a, b = subtree(left, L, prior), subtree(right, R, prior)
    base = (1 - p) * a + p * b
    if row == 15:
        return base
    assert 0 < p < F(1, 2)
    x, y = observation(L, row, prior), observation(R, row, prior)
    known = prior + (row,)
    future = max(F(), a - subtree(left, L, known))
    charge = pub.price(p, x, y, future)[1]
    return base + charge


def gross():
    # On category 0 in both quartets reconcile one more bit in each.
    reward = final_bit.payoff(final_bit.SHIFT)
    total = box(0)
    for D, checks, tests in FINAL:
        value = entropy(D, checks + tests) - entropy(D, checks)
        if D == (0,):
            value += 2 * reward
        print(
            "Leaf",
            D,
            "probability",
            box(F(weight(D), M * M)),
            "value before status charges",
            value,
            flush=True,
        )
        total += F(weight(D), M * M) * value
    assert sum(D == (0,) for D, _, _ in FINAL) == 1
    return total


def net():
    value = F(gross().l, S)
    hidden, opened = subtree(TREE, ALL), subtree(TREE, ALL, (A,))
    credit = max(F(), hidden - opened)
    x = observation(ALL, A, ())
    pay = pub.price(Q, x, ar.ERASED, credit)[1]
    ans = (1 - Q) * (value - hidden) + Q - pay
    print("Conditional gross at upper success", box(value))
    print("Charges below the representative", box(hidden), box(opened))
    print("Representative clean entropy", x[0])
    print("Net representative fee", box(pay))
    print("New net on one matched pair at least", down(box(ans)))
    return ans
