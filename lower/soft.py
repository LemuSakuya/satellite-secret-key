"""Allow both classes of surviving statuses in a direct residual group."""

from collections import Counter
from functools import lru_cache

import arithmetic as ar
import pricing as pub
import pool
import parity_match as pm
from arithmetic import S, F, box, down

if not __debug__:
    raise RuntimeError("Assertions required")

N = 4


def primary(p, channels, credits, additional):
    # W_z is a coarsened reading for a single status z
    probes = tuple(ar.group(x) for x in channels)
    P = [(1 + (1 - 2 * p) ** j) / 2 for j in range(N + 1)]
    Q = [1 - x for x in P]

    @lru_cache(None)
    def parity(a, b):
        if a + b == 1:
            return probes[b]
        z = int(not a)
        return ar.group(ar.parity(probes[z], parity(a - 1 + z, b - z)))

    @lru_cache(None)
    def terminal(a, b):
        prior = F(ar.channel(parity(a, b))[0].u, S)
        if a + b == 1:
            return prior - credits[b]
        if a:
            prior -= a * additional(0, a - 1, b, parity(a - 1, b))
        if b:
            prior -= b * additional(1, a, b - 1, parity(a, b - 1))
        return prior

    @lru_cache(None)
    def suffix(n, z):
        if n == 1:
            return Counter({(1 - z, z): F(1)})
        result = Counter()
        if z:
            i = n // 2
            j = n - i
            t = Q[i] * P[j] / Q[n]
            for e, w in enumerate((t, 1 - t)):
                for key, v in suffix(j, e).items():
                    result[key] += w * v
        else:
            j = n - 1
            rho = p * Q[j] / P[n]
            for e, w in enumerate((1 - rho, rho)):
                for (a, b), v in suffix(j, e).items():
                    result[a + 1 - e, b + e] += w * v
        assert sum(result.values()) == 1
        return result

    @lru_cache(None)
    def peer(z, a, b):
        other = parity(a, b)
        signal = pool.degrade(ar.shared(probes[z], other), 128)
        joint = pool.degrade(ar.parity(probes[z], other), 128)
        # For any independent observed bits X,Y, the extra disclosure
        # I(X;X+Y|O_X,O_Y) equals H(X+Y|O_X,O_Y)-H(Y|O_Y).
        debit = F((ar.channel(joint)[0] - ar.channel(other)[0]).u, S)
        assert debit >= 0
        return signal, debit

    @lru_cache(None)
    def solve(n, z, a, b):
        if n == 1:
            return terminal(a + 1 - z, b + z)
        if z:
            i = n // 2
            j = n - i
            t = Q[i] * P[j] / Q[n]
            return t * (solve(i, 1, 0, 0) + solve(j, 0, a, b)) + (1 - t) * (
                solve(i, 0, 0, 0) + solve(j, 1, a, b)
            )
        j = n - 1
        rho = p * Q[j] / P[n]
        channels = []
        grants = []
        keep = []
        for e in (0, 1):
            labels = []
            correction = F()
            for (r, s), w in suffix(j, e).items():
                signal, cost = peer(e, a + r, b + s)
                labels.append((w, signal))
                correction += w * cost
            channels.append(ar.mix(labels))
            before = solve(j, e, a + 1 - e, b + e)
            after = solve(j, e, a, b) - credits[e]
            grants.append(max(F(), before - after - correction))
            keep.append(before)
        return (
            (1 - rho) * keep[0] + rho * keep[1] + pub.multiple(rho, *channels, *grants)
        )

    return (P[N] * solve(N, 0, 0, 0) + Q[N] * solve(N, 1, 0, 0)) / N


def net():
    q = pm.bad(N)
    good = pm.even_head()
    fail = pm.odd_local()[1]
    labels = (pm.power(good, 2), pm.power(fail, 4))
    siblings = (good, pm.power(fail, 3))
    procedures = (pm.even_cost, pm.odd_cost)
    h = [F(ar.channel(w)[0].l, S) for w in labels]
    print("Ordinary input quartets per completion", box(pm.demand(N)))
    print("Common parity error probability", box(q))
    print("Parity entropy lower endpoints", *(down(box(x)) for x in h), flush=True)
    hidden = [f(side) for f, side in zip(procedures, siblings, strict=True)]
    known = [f(None) for f in procedures]
    print("Lower fees with peers", *(box(x) for x in hidden))
    print("Lower fees with known parity", *(box(x) for x in known), flush=True)
    credits = [2 * max(F(), x - y) for x, y in zip(hidden, known, strict=True)]

    @lru_cache(None)
    def extra(z, a, b, peer):
        view = pool.degrade(ar.shared(siblings[z], peer), 16)
        saving = 2 * max(F(), hidden[z] - procedures[z](view))
        print("Status", z, "peers", a, b, "saving", down(box(saving)), flush=True)
        return saving

    fee = primary(q, labels, credits, extra)
    even = h[0] + 2 * (pm.even_gross() - hidden[0])
    # For odd groups only the first retained half can enter a mixed call.
    # Its frequency is included in the main allocation, without a credit here.
    odd = h[1] + 4 * pm.qt.gross(1) - 2 * (hidden[1] + known[1])
    result = (1 - q) * even + q * odd - fee
    print("Common parity price", box(fee))
    print("Budget per completion", box(result), flush=True)
    return result


if __name__ == "__main__":
    net()
