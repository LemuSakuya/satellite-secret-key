"""Cancel publicly recoverable positions inside each pending group."""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache

from arithmetic import S, ERASED, BLANK, shared, channel, mix
from pricing import multiple, price


def calculate(q, powers, credits, N=None):
    size = len(credits) - 1
    assert len(powers) == len(credits) and N in (None, size)
    P = [(1 + (1 - 2 * q) ** j) / 2 for j in range(size + 1)]
    Q = [1 - u for u in P]
    G = [(1 - q) ** j / P[j] for j in range(size + 1)]
    h = [F()] + [F(channel(x)[0].u, S) for x in powers[1:]]
    W = channel(powers[1])
    marked = credits[1]

    @lru_cache(None)
    def odd_clean(n):
        if n == 1:
            return Counter()
        a = n // 2
        b = n - a
        t = Q[a] * P[b] / Q[n]
        out = Counter({b: t * G[b]})
        for g, p in odd_clean(b).items():
            out[g] += (1 - t) * p
        return out

    @lru_cache(None)
    def solve(n, z, k):
        # k is the number of unmarked clean positions already peeled
        # along this remainder. At -1 its XOR was already charged one bit.
        assert 0 < n <= size and z in (0, 1) and -1 <= k <= size - n
        if n == 1:
            if k < 0:
                return F()
            if z:
                return F(1)
            return h[k + 1] - (k + 1) * credits[k + 1]
        if z:
            i = n // 2
            j = n - i
            t = Q[i] * P[j] / Q[n]
            return t * (solve(i, 1, 0) + solve(j, 0, k)) + (1 - t) * (
                solve(i, 0, 0) + solve(j, 1, k)
            )
        j = n - 1
        p = q * Q[j] / P[n]
        if k < 0:
            aux = price(p, W, ERASED, marked)[1]
            return aux + (1 - p) * solve(j, 0, -1) + p * solve(j, 1, -1)

        # Every later mark in the same group may be restored when
        # the auxiliary calls are charged in reverse chronological order.
        a = [(G[j], shared(powers[1], powers[k + j]))]
        if G[j] < 1:
            a.append((1 - G[j], powers[1]))
        b = [(v, powers[k + r]) for r, v in odd_clean(j).items()]
        left = 1 - sum(v for v, _ in b)
        assert left > 0
        clean, bad = mix(a), mix(b + [(left, BLANK)])
        before = solve(j, 0, k + 1), 1 + solve(j, 1, -1)
        after = solve(j, 0, k) - marked, solve(j, 1, k)
        c = max(F(), before[0] - after[0] - F((W[0] - clean[0]).u, S))
        d = max(F(), before[1] - after[1] - F((ERASED[0] - bad[0]).u, S))
        return (1 - p) * before[0] + p * before[1] + multiple(p, clean, bad, c, d)

    return (P[size] * solve(size, 0, 0) + Q[size] * solve(size, 1, 0)) / size
