"""Directed status pricing from Bernstein coefficients and primary splits."""

from functools import lru_cache
from math import comb, factorial

import auxiliary as a
from arithmetic import S, F, box, h

G = 4096
ORDER = 5
CAP = 4
MAX = 256
LEVELS = 40
MENU = (4, 8, 16, 32, 64, 128, 256)
assert MAX == a.N and G == a.G == 4 * a.GRID


@lru_cache(None)
def parent_entropy(n, j):
    return a.entropy((1 - box(F(G - 2 * j, G)) ** n) / 2)


def weights(n, j):
    """Degree-elevated low-activity weights for each individual error pattern."""
    d = min(ORDER, n)
    u = j - 1
    v = G - j
    # (w)_r * (j-1)^(w-r) and (w)_r * (G-j)^(w-r)
    A = [[u**w for w in range(n + 1)]]
    B = [[v**w for w in range(n + 1)]]
    for i in range(d):
        A.append([0] + [w * A[-1][w - 1] for w in range(1, n + 1)])
        B.append([0] + [w * B[-1][w - 1] for w in range(1, n + 1)])
    cells = [[0] * (n + 1) for _ in range(d + 1)]
    for r in range(d + 1):
        for s in range(d + 1 - r):
            data = [
                x * y * factorial(d - r - s)
                for x, y in zip(A[r], reversed(B[s]), strict=True)
            ]
            for t in range(r, d - s + 1):
                c = comb(t, r) * comb(d - t, s)
                cells[t] = [x + c * y for x, y in zip(cells[t], data, strict=True)]
    den = G**n * factorial(d)
    tail = sum(
        comb(n, i) * (G - 1) ** (n - i) for i in range(d + 1, n + 1)
    ) * factorial(d)
    C = a.coefficients(MAX)[0][n]
    assert all(
        sum(x * y for x, y in zip(c, C, strict=True)) + tail == den for c in cells
    )
    return cells, den, tail


@lru_cache(None)
def row(n, j):
    """Affine numerators and a common self-call denominator at each index."""
    _, H, U = a.coefficients(MAX)
    A = a.calls(n)
    d = min(ORDER, n)
    cells, den, tail = weights(n, j)
    c0 = parent_entropy(n, j - 1)
    c1 = parent_entropy(n, j)
    # The conditional singleton prior is maximized at the right endpoint.
    ks = []
    for b in range(2, n + 1):
        num = j * G * (G ** (b - 1) - (G - 2 * j) ** (b - 1))
        div = G**b + (G - 2 * j) ** b
        ks.append(a.ceildiv(num, div))
    assert min(ks) >= 1 and max(ks) <= j
    child = {}
    for k, vec in zip(ks, A[2:], strict=True):
        prev = child.setdefault(k, [0] * (n + 1))
        for w, y in enumerate(vec):
            prev[w] += y
    out = []
    for t in range(d, -1, -1):
        values = cells[t]
        fail = a.ceildiv(S * n * tail, den)
        childrow = {
            k: sum(x * y for x, y in zip(vec, values, strict=True)) * S // den
            for k, vec in child.items()
        }
        # Move calls to the same grid interval to the left of the inequality.
        D = a.ceildiv(n * S * ((j - 1) * d + t), d * G) - childrow.pop(j, 0)
        assert D > 0
        extra = ((d - t) * c0 + t * c1) // d

        def vec(table, values=values, fail=fail):
            C = [0] * (n + 2)
            for w, z in enumerate(table[n]):
                for f, y in z:
                    C[f] += y * values[w]
            return C[0] // den - fail, tuple(
                (f, x * S // den) for f, x in enumerate(C) if f and x * S // den
            )

        hx, hy = vec(H)
        ux, uy = vec(U)
        out.append(
            (D, tuple((k, x) for k, x in childrow.items() if x), hx, hy, ux + extra, uy)
        )
    return out


def improve(p, profile, e0, e1, L, basegrid):
    """Increasing interval indices, nonincreasing saving per incoming error."""
    param = [0, e0, e1] + L[2:]
    out = [0]
    top = a.ceildiv(p.numerator * G, p.denominator)
    for j in range(1, top + 1):
        old = max(a.unit_slope(j, profile), basegrid[(j + 3) // 4])
        best = old
        if j > 1:
            for n in MENU:
                if n * j > G * 4:
                    break
                # Either root choice must satisfy every Bernstein coefficient.
                hv = uv = CAP * S
                for D, child, hc, hv0, uc, uv0 in row(n, j):
                    y = sum(x * out[k] for k, x in child)
                    if hv > best:
                        hv = min(
                            hv, (hc * S + sum(x * param[k] for k, x in hv0) + y) // D
                        )
                    if uv > best:
                        uv = min(
                            uv, (uc * S + sum(x * param[k] for k, x in uv0) + y) // D
                        )
                    if max(uv, hv) <= best:
                        break
                best = max(best, hv, uv)
            best = min(best, out[-1])
        assert old <= best <= CAP * S
        out.append(best)
    return [max(0, v - (CAP * S >> LEVELS)) for v in out]


def credit(R):
    return sum(v // (2 * j * (2 * j - 1)) for j, v in enumerate(R, 1)) * S // a.LN2.u


def mixed(t, z, w, x, y):
    return tuple(
        a.combine(t, v * e // S, u * d // S)
        for u, v, d, e in zip(z, w, x, y, strict=True)
    )


def collapse(t, z, w):
    return tuple(a.combine(t, x, y) for x, y in zip(z, w, strict=True))


def bonus(n, p, P, Q, W, L, e1, z, w, bases, R0, R1):
    """Replace the price for a singleton with up to two clean predecessors."""
    if n > 16:
        return 0
    total = 0
    for j in range(min(3, n - 1)):
        m = n - j
        prior = p * Q[m - 1] / P[m]

        def probe(t, j=j):
            return [x * y**j // (S**j) for x, y in zip(t, z[: a.TERMS], strict=True)]

        y0 = probe(R0[m - 1])
        y1 = probe(R1[m - 1])
        better = a.improved_slope(a.cutoff(prior), *a.upgraded(z, w, L, e1, y0, y1))
        if better > bases[m]:
            total += (W[j] * p * Q[m - 1] / P[n]).l * (better - bases[m]) // S
    return total


@lru_cache(1024)
def benefit(p, Z0, Z1, *, singleton_credit=0, failure_credit=0, bonus_policy=bonus):
    """Primary recursion with hidden singletons and optional parity subcalls."""
    if not 0 < p < F(1, 2):
        return 0, 0, "SW"
    L = a.deficits(Z0, a.N)
    # Optional future saving for a directly known clean input. All parity
    # moments and enhanced-channel probes retain their original values.
    assert 0 <= singleton_credit <= S - L[1]
    e0 = S - L[1] - singleton_credit
    e1 = S - a.deficits(Z1, 1)[1] - failure_credit
    assert e1 >= 0 and failure_credit >= 0
    profile = a.minorant(e0, e1, L)
    grid = a.improve(p, a.N, lambda j: a.unit_slope(j * (a.G // a.GRID), profile))
    higher = improve(p, profile, e0, e1, L, grid)
    q = box(p)
    P = [box(1)]
    W = [box(1)]
    for m in range(1, a.N + 1):
        P.append(P[-1] * (1 - q) + (1 - P[-1]) * q)
        W.append(W[-1] * (1 - q))
    Q = [1 - x for x in P]
    U0 = [0, -e0]
    U1 = [0, -e1]
    H0 = [0, 0]
    H1 = [0, 0]
    z, w = Z0[: a.TERMS], Z1[: a.TERMS]
    R0 = [None, z]
    R1 = [None, w]
    bases = [0, 0]
    best = 0, 0, "SW"
    combine = a.combine
    for m in range(2, a.N + 1):
        r = q * Q[m - 1] / P[m]
        idx = min(len(higher) - 1, a.cutoff(r))
        base = max(a.unit_slope(idx, profile), grid[(idx + 3) // 4], higher[idx])
        bases.append(base)
        inc = bonus_policy(m, q, P, Q, W, L, e1, Z0, Z1, bases, R0, R1)
        x = combine(r, H1[-1], H0[-1]) + base * r.l // S
        H0.append(x)
        u = mixed(r, z, w, R0[-1], R1[-1])
        R0.append(u)
        clean = (W[m] / P[m]).l * L[m] // S
        U0.append(x + inc - S + max(credit(u), clean))
        # Split an even direct node into two hidden halves.
        if m in (4, 8, 16):
            i = m // 2
            prior = Q[i] * Q[i] / P[m]
            z0, z1 = R0[i], R1[i]
            Lx = a.deficits(z0, a.N)
            e1x = S - a.deficits(z1, 1)[1]
            gain = a.improved_slope(
                a.cutoff(prior), *a.upgraded(z0, z1, Lx, e1x, z0, z1)
            )
            y = combine(prior, 2 * H1[i], 2 * H0[i]) + gain * prior.l // S
            U0[-1] = max(U0[-1], y - S + credit(mixed(prior, z0, z1, z0, z1)))
        # At odd status, try a compressed singleton before direct splits.
        if m > 2:
            s = q * P[m - 1] / Q[m]
            assert s.u < S // 2
            gain = a.unit_slope(a.cutoff(s), profile) * s.l // S
            a1 = combine(s, H0[-2], H1[-1]) + gain
            b1 = mixed(s, z, w, R1[-1], R0[-2])
            u1 = a1 - S + credit(b1)
        else:
            a1 = u1 = -10 * S
            b1 = None
        options = range(1, m) if m <= 14 else range(m // 2 - 2, m // 2 + 2)
        for i in options:
            k = m - i
            t = P[i] * Q[k] / Q[m]
            c = a.entropy(t)
            v = c + combine(t, U0[i] + H1[k], U1[i] + H0[k])
            y = c + combine(t, U0[i] + U1[k], U1[i] + U0[k])
            if v > a1:
                a1 = v
                b1 = collapse(t, R1[k], R0[k])
            u1 = max(u1, y)
            # Keep the even hidden singleton path at small sizes for bonus().
            if m > 16:
                r = Q[i] * Q[k] / P[m]
                c = a.entropy(r)
                g = combine(r, H1[i] + H1[k], H0[i] + H0[k])
                if g > H0[m]:
                    H0[m] = g
                    R0[m] = mixed(r, R0[i], R1[i], R0[k], R1[k])
                    U0[m] = max(U0[m], g - S + credit(R0[m]))
                v = c + combine(r, U1[i] + H1[k], U0[i] + H0[k])
                if v > H0[m]:
                    H0[m] = v
                    R0[m] = collapse(r, R1[k], R0[k])
                U0[m] = max(U0[m], c + combine(r, U1[i] + U1[k], U0[i] + U0[k]))
        assert b1
        H1.append(a1)
        U1.append(u1)
        R1.append(b1)
        hidden = combine(P[m], H0[m], H1[m])
        direct = a.entropy(Q[m]) + combine(P[m], U0[m], U1[m])
        best = max(best, (hidden // m, m, "H"), (direct // m, m, "U"))
    return best


def base_charge(q, x, y):
    z0, z1 = tuple(x[1]), tuple(y[1])
    reported = ((1 - q) * x[0] + q * y[0]).u
    saved = max(a.benefit(q, z0, z1)[0], benefit(q, z0, z1)[0])
    return min(reported, h(q).u - saved)


def price(q, x, y, future):
    """Return the old charge and the new charge net of the clean credit."""
    old = base_charge(q, x, y)
    if future <= 0:
        return F(old, S), F(old, S)
    z0, z1 = tuple(x[1]), tuple(y[1])
    credit = min(box(future).l, x[0].l, S - a.deficits(z0, 1)[1])
    assert credit >= 0
    direct = ((1 - q) * (x[0] - F(credit, S)) + q * y[0]).u
    saved = benefit(q, z0, z1, singleton_credit=credit)[0]
    result = min(old, direct, h(q).u - saved)
    assert result >= 0
    return F(old, S), F(result, S)


def multiple(q, x, y, ok, bad):
    # Both kinds of marked singletons can change future prices.
    prior = price(q, x, y, ok)[1]
    if not bad:
        return prior
    z0, z1 = tuple(x[1]), tuple(y[1])
    c = min(box(ok).l, x[0].l, S - a.deficits(z0, 1)[1])
    d = min(box(bad).l, y[0].l, S - a.deficits(z1, 1)[1])
    assert c >= 0 and d >= 0
    direct = ((1 - q) * (x[0] - F(c, S)) + q * (y[0] - F(d, S))).u
    saved = benefit(q, z0, z1, singleton_credit=c, failure_credit=d)[0]
    return min(prior, F(direct, S), F(h(q).u - saved, S))
