"""Direct enumeration of a quartet, likelihood pairs, and the final shift."""

from collections import Counter
from functools import lru_cache
from itertools import product
from math import comb, prod

from arithmetic import F, S, box, h, lg, terms

SETS = (((0, 15), (3, 12), (5, 6, 9, 10)), ((4, 8), (7, 11)))
E00, E01, E1 = SETS[0]
ROWS = ((15,), (3, 12))
TABLE = ((3025, 169, 715, 715), (256, 256, 256, 256))
BITS = range(16)
KNOWN = Counter({(1, 0): 1})


def word_mass(k, d):
    return 4624 ** (k - d.bit_count()) * 1024 ** d.bit_count()


def mass(k, D):
    return sum(word_mass(k, d) for d in D)


EVEN = F(sum(mass(4, d) for d in SETS[0]), 5648**4)
Q = F(mass(4, E1), 5648**4) / EVEN
R = F(mass(4, E01), mass(4, E00) + mass(4, E01))
T = F(1024**2, 4624**2 + 1024**2)
assert T == F(mass(4, SETS[1][1]), sum(mass(4, d) for d in SETS[1]))


def group_cost(size):
    if size == 1:
        return F(1)
    assert size in (2, 4)
    p = F(4352 ** (size // 2), 4352 ** (size // 2) + 5648 ** (size // 2))
    return 2 * group_cost(size // 2) / (p * p + (1 - p) ** 2)


def syndrome(x, H):
    return sum(((x & v).bit_count() % 2) << j for j, v in enumerate(H))


def parity(v):
    return v.bit_count() % 2


def together(first, second):
    out = Counter()
    for (x, y), n in first.items():
        for (u, v), m in second.items():
            out[x * u, y * v] += n * m
    return out


@lru_cache(None)
def clean(D, H):
    """Counts of the tie pattern t and the first-error syndrome."""
    M = [[0] * (1 << len(H)) for _ in BITS]
    for d, t, n in product(D, BITS, BITS):
        h = syndrome(n, H)
        M[t][h] += prod(
            TABLE[(d >> j) & 1][((n >> j) & 1) + 2 * ((t >> j) & 1)] for j in range(4)
        )
    assert sum(map(sum, M)) == mass(4, D)
    return M


def aligned(W):
    """Both orientations are needed inside a later test."""
    h = Counter()
    for t in BITS:
        for x, y in zip(W[t], W[t ^ 15], strict=True):
            h[x, y] += 1
    assert all(h[x, y] == h[y, x] for x, y in h)
    return h


@lru_cache(None)
def head(e, theta):
    """One quartet's observation of its parity representative."""
    if theta == 0:
        h = Counter()
        for D in SETS[e]:
            h.update(aligned(clean(D, ROWS[e])))
        assert sum(x * j for (x, _), j in h.items()) * (1 + e) == (
            5648**4 * ((1 - EVEN) if e else EVEN)
        )
        return h
    # With upper error one both parties disclose only the initial row 15.
    W = [[0, 0] for _ in BITS]
    for d, t, n in product(BITS, repeat=3):
        if parity(d) == e:
            W[t][parity((t & d) ^ n)] += 55 ** (4 - n.bit_count()) * 13 ** n.bit_count()
    assert sum(map(sum, W)) == 16 * 8 * 68**4
    return aligned(W)


def test_pairs(leaves, row, other, prior=()):
    """Keep both likelihood orientations for the next test."""
    out = Counter()
    checks = (15,) + prior
    width = 1 << len(checks)
    for dset in leaves:
        assert all(parity(row & d) == 0 for d in dset)
        tab = clean(dset, checks + (row,))
        for t, j in product(BITS, range(width)):
            x, y = tab[t][j], tab[t][j + width]
            a, b = tab[t ^ 15][j], tab[t ^ 15][j + width]
            for (u, v), freq in other.items():
                out[x * u + a * v, y * u + b * v] += freq
    return out


def joint(other):
    tab = clean(E00, (15, 5, 3))
    raw = Counter()
    for t, j in product(BITS, range(2)):
        for (u, v), n in other.items():
            row = tuple(
                u * tab[t][j + k] + v * tab[t ^ 15][j + k] for k in (0, 2, 4, 6)
            )
            raw[row] += n
    return raw


@lru_cache(None)
def logged(k):
    return lg(k)


def entropy(freq):
    counts = Counter(freq)
    n = sum(x * c for x, c in counts.items())
    return logged(n) - sum(
        (logged(x) * F(x * c, n) for x, c in counts.items() if x), box(0)
    )


def projected_entropy(d, rows):
    return entropy(v for row in clean(d, rows) for v in row)


@lru_cache(None)
def gross(e):
    ans = box(0)
    den = sum(mass(4, d) for d in SETS[e])
    for d in SETS[e]:
        raw = projected_entropy(d, ROWS[e])
        if d == E00:
            end = projected_entropy(d, (1, 2, 4, 8)) - entropy(
                word_mass(4, b) for b in d
            )
        else:
            extra = (1,) if e else ((3,) if d == E1 else (3, 5))
            end = projected_entropy(d, ROWS[e] + extra)
        ans += F(mass(4, d), den) * (end - raw)
    return F(ans.l, S)


def first_clean(other=KNOWN):
    data = test_pairs((E00, E01), 3, other)
    return terms((x, y, n) for (x, y), n in data.items())


def second_clean(side=None, other=KNOWN):
    raw = joint(other)
    if side is None:
        return terms(
            (x, y, m) for (a, b, c, d), m in raw.items() for x, y in ((a, b), (c, d))
        )
    return terms(
        (a * u + c * v, b * u + d * v, m * f)
        for (a, b, c, d), m in raw.items()
        for x, y, f in side
        for u, v in ((x, y), (y, x))
    )


def odd_clean(other=KNOWN):
    table = clean(SETS[1][0], (3, 12, 1))
    return terms(
        (
            u * table[t][j] + v * table[15 ^ t][j],
            u * table[t][j + 4] + v * table[15 ^ t][j + 4],
            n,
        )
        for t in BITS
        for j in range(4)
        for (u, v), n in other.items()
    )


SHIFT = F(28261, 10**8)
P = F(32**8, 68**8 + 32**8)
EVENT = F(mass(4, (0, 15)), 5648**4)
assert P == F(mass(4, (15,)), mass(4, (0, 15)))


def payoff(eta):
    v = [F(55 ** (8 - j) * 13**j + 16**8, 68**8 + 32**8) for j in range(9)]
    assert sum(comb(8, j) * x for j, x in enumerate(v)) == 1
    e = box(0)
    for j, x in enumerate(v):
        y = v[8 - j]
        e += comb(8, j) * (x + y) / 2 * h(((1 - eta) * x + eta * y) / (x + y))
    return e - h((1 - eta) * P + eta * (1 - P))


def extra():
    inc = payoff(SHIFT) - payoff(F())
    return F((F(2824, 10000) * EVENT * inc / 4).l, S)
