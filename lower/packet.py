"""Cross-level binary calls on four inputs with different priors."""

from fractions import Fraction as F
from functools import lru_cache
import intersect

import arithmetic as ar
import combined
import crossed
import chain_price as cp
import cube
import peer_rows as cues
import minority
import parity_match as pm
import pool
import quartets as qt
import relay
import substitute
import whole
from arithmetic import S, box, down

A = (1, 0, 1, 0)
B = (1, 0, 0, 0)
RATIO = F(21, 50)
Q = F(crossed.weight(crossed.group(5, crossed.ALL)[1]), crossed.M**2)
assert 0 < Q < F(1, 2)


def bundle(schedule, row, rep, extra, other, same):
    return intersect.price(schedule, row, rep, extra, other, same)


def oriented(probe):
    if not probe:
        return ar.BLANK
    return ar.terms((a, b, n) for (a, b), n in probe.items())


def odd(opened):
    fee_known = substitute.effective(1, opened)
    value, law, hidden, credit, fee = whole.net(1, known=fee_known, detail=True)
    one = qt.head(1, 1)
    bad = qt.together(one, one)
    fail = ar.terms((a, b, w) for (a, b), w in bad.items())
    rep = (minority.Q, (law, fail), (credit, F()))
    v0 = cues.basic_clean(pm.even_head(), True)
    extra = max(F(), hidden - minority.later(ar.coarse(ar.group(v0))))
    print("O price and mixed peer saving", box(fee), box(extra), flush=True)
    return value, (rep, fee, extra)


def second(even, odd_value, offer):
    rep, price, extra = offer

    @lru_cache(None)
    def v_fee(signal):
        base, row, old, other, same = cues.quote(signal, True, rep[1][0])
        assert row[0] == Q
        cost = bundle(A, row, rep, extra, other, same)
        tailored = min(old, (cost - 2 * price) / 2)
        assert tailored > 0
        print(
            "V cues", box(other), box(same), "saving", box(old - tailored), flush=True
        )
        return base + tailored

    q = pm.bad(4)
    o, g = relay.odd_head()
    lower = (pm.even_head(), o)
    upper = tuple(pm.power(w, 2) for w in lower)
    h = tuple(F(ar.channel(w)[0].l, S) for w in upper)
    gross = (pm.even_gross(), g)
    fun = (v_fee, relay.odd_fee)
    fees = tuple(fn(w) for fn, w in zip(fun, lower, strict=True))
    branch = tuple(2 * (x - y) for x, y in zip(gross, fees, strict=True))
    credits = tuple(4 * x - y for x, y in zip((even, odd_value), branch, strict=True))
    assert all(0 <= x <= y for x, y in zip(credits, h, strict=True))

    @lru_cache(None)
    def saved(z, a, b, peer):
        signal = pool.degrade(ar.shared(lower[z], peer), 16)
        return max(F(), 2 * (fees[z] - fun[z](signal)))

    print("Paired lower fees at P", *(box(x) for x in fees))
    print("P independent continuation credits", *(box(x) for x in credits), flush=True)
    f = intersect.primary(q, upper, credits, saved)
    value = (1 - q) * (h[0] + branch[0]) + q * (h[1] + branch[1]) - f
    u0 = cues.basic_clean(ar.BLANK, False)
    more = saved(0, 1, 0, ar.group(u0))
    print("P price and mixed peer saving", box(f), box(more))
    print("P net", down(box(value)), flush=True)
    return value, ((q, upper, credits), f, more)


def first(even, offer):
    rep, f, extra = offer

    class Procedure:
        prepare = staticmethod(cp.prepare)

        @staticmethod
        def later(probe):
            base, row, old, other, same = cues.quote(oriented(probe), False, rep[1][0])
            assert row[0] == Q
            x = min(old, (bundle(A, row, rep, extra, other, same) - 2 * f) / 2)
            y = min(old, (bundle(B, row, rep, extra, other, same) - f) / 3)
            assert min(x, y) > 0
            print(
                "U cues",
                box(other),
                box(same),
                "savings",
                box(old - x),
                box(old - y),
                flush=True,
            )
            return base + RATIO * x + (1 - RATIO) * y

    known = substitute.effective(0, even)
    return whole.net(0, Procedure, known)


@lru_cache(None)
def singles(q, n):
    P = [(1 + (1 - 2 * q) ** j) / 2 for j in range(n + 1)]

    @lru_cache(None)
    def count(k, z):
        if k == 1:
            return F(1 - z), F()
        if not z:
            t = q * (1 - P[k - 1]) / P[k]
            return F(), (1 - t) * count(k - 1, 0)[1] + t * count(k - 1, 1)[1]
        i = k // 2
        j = k - i
        t = (1 - P[i]) * P[j] / (1 - P[k])
        suffix = other = F()
        for a, w in enumerate((1 - t, t)):
            x, y = count(j, 1 - a)
            suffix += w * x
            other += w * (y + sum(count(i, a)))
        return suffix, other

    return (P[n] * sum(count(n, 0)) + (1 - P[n]) * sum(count(n, 1))) / n


def guarantee(f0, f1, m0, m1, freq):
    p = pm.bad(4)
    o = minority.Q
    e = crossed.Q

    zE = singles(e, 16)
    zO = min(singles(o, 8), intersect.mass_single(A, Q, o))
    zP = min(
        intersect.direct_singletons(p),
        intersect.mass_single(A, Q, p),
        intersect.mass_single(B, Q, p),
    )
    u_max = m0 * (1 - e - zE)
    v_max = 2 * freq * (1 - p - zP)
    p_short = freq - (RATIO + (1 - RATIO) / 3) * u_max
    o_short = m1 - v_max
    assert min(p_short, o_short) > 0
    print("Max U and V", box(u_max), box(v_max))
    print("P and O surpluses", box(p_short), box(o_short))
    print("Guaranteed singleton fractions", *(box(x) for x in (zE, zO, zP)))
    stock = f0 + 2 * m0 * zE + 4 * freq * zP
    demand = f1 + 2 * m1 * zO
    surplus = (1 - qt.Q) * stock - F(8, 10) * (demand + 4 * freq * p)
    assert surplus > 0
    print("B surplus", box(surplus), flush=True)
    return stock, demand


def solve(even, odd_value, savings):
    (f0, f1), (m0, m1), freq = combined.frequencies(4)
    stock, demand = guarantee(f0, f1, m0, m1, freq)
    gain = combined.allocation(stock, demand, savings, cube.class_law(qt.Q))
    o, offer = odd(odd_value)
    p, offer = second(even, odd_value + min(savings), offer)
    e = first(even, offer)
    total = F()
    for name, x in [
        ("Open even", f0 * even),
        ("Open odd", f1 * odd_value),
        ("Mixed", gain),
        ("Matched even", m0 * e),
        ("Matched odd", m1 * o),
        ("Regrouped", freq * p),
    ]:
        print(name, "per sample", down(box(x)))
        total += x
    print("Combined lower bound", down(box(total)))
    return total
