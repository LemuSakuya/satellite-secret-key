"""Fast structural and arithmetic checks. This does not price the full schedule."""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
import json

import arithmetic as ar
import auxiliary
import combined
import crossed
import cube
import intersect
import minority
import packet
import parity_match as pm
import pool
import quartets as qt
import refine
import source

if not __debug__:
    raise RuntimeError("Assertions required")


def arithmetic():
    # A missing peer list becomes the single integer-weight erasure.
    trivial = ar.mix([(1, ar.BLANK)])
    assert trivial[0].l <= ar.S <= trivial[0].u and not any(trivial[1])
    check = ar.mix([(1, qt.first_clean()), (2, ar.BLANK)])
    exact = ar.mix([(F(1, 3), qt.first_clean()), (F(2, 3), ar.BLANK)])
    assert (check[0].l, check[0].u, check[1]) == (exact[0].l, exact[0].u, exact[1])
    for k in range(65):
        u, v = 64 + k, 64
        x = F(u - v, u + v)
        partial = 2 * sum(x**j / j for j in range(1, 96, 2))
        tail = 2 * x**97 / (97 * (1 - x*x))
        value = ar.ln_ratio(u, v)
        assert F(value.l, ar.S) <= partial <= partial + tail <= F(value.u, ar.S)
    first, second = qt.first_clean(), qt.odd_clean()
    for a, b in product((ar.BLANK, first, second), repeat=2):
        for n in (8, 16, 64, 128):
            assert ar.compressed(a, b, n) == pool.degrade(ar.parity(a, b), n)
            assert ar.compressed(a, b, n, same=True) == pool.degrade(ar.shared(a, b), n)
    print("Checked 65 logarithm enclosures and 72 grouped product identities.")


def auxiliary_counts():
    """Enumerate individual patterns independently of packed polynomial digits."""
    @lru_cache(None)
    def split(n, pattern, direct):
        form, calls = Counter(), Counter()
        if n == 1:
            if direct:
                form[1 + pattern] = -1
            return form, calls
        if pattern.bit_count() % 2:
            i = n // 2
            form[0] += ar.h(F(i, n)).l
            children = ((i, pattern % (1 << i), True), (n-i, pattern >> i, direct))
        else:
            if direct:
                form[0] -= ar.S
                if not pattern:
                    form[n+1] += 1
            if pattern & 1:
                calls[n] += 1
            children = ((n-1, pattern >> 1, False),)
        for child in children:
            a, b = split(*child)
            form.update(a)
            calls.update(b)
        return form, calls

    _, hidden, direct = auxiliary.coefficients(10)
    for n in range(2, 11):
        count = auxiliary.calls(n)
        for root, target in enumerate((hidden, direct)):
            forms = [Counter() for _ in range(n+1)]
            totals = [Counter() for _ in range(n+1)]
            for pattern in range(1 << n):
                f, c = split(n, pattern, bool(root))
                w = pattern.bit_count()
                forms[w].update(f)
                totals[w].update(c)
            for w, form in enumerate(forms):
                assert {k:v for k,v in form.items() if v} == dict(target[n][w])
                assert all(totals[w][k] == count[k][w] for k in range(2, n+1))
    print("Direct pattern counts match both auxiliary states through length 10.")


def quotas():
    (f0, f1), (m0, m1), freq = combined.frequencies(4)
    w, t, beta = packet.guarantee(f0, f1, m0, m1, freq)
    p = pm.bad(4)
    dz = cube.class_law(minority.Q)[1] - packet.singles(minority.Q, 8)
    failed = tuple(refine.failed_p(s, p) for s in ((1, 1, 1, 1), packet.A, packet.B))
    assert 0 < dz < beta and min(failed) == intersect.direct_singletons(p)
    vmax = 2 * freq * (1 - p - intersect.direct_singletons(p))
    bmin = 2 * dz * m1 + 4 * freq * min(failed)
    bmax = 2 * dz * (m1 - vmax) + 2 * beta * vmax + 4 * freq * p
    dmax = f0 + 2*m0*(1 - crossed.Q) + 4*freq*(1-p) - w
    s = cube.class_law(qt.Q)[1]
    B = (1 - qt.Q) * w - F(4, 5)*t
    k = (s*w - (B - F(4, 5)*bmin)*F(5, 13)) / dmax
    assert 0 < bmin <= bmax and dmax > 0 and k > 0
    # The resource residuals are affine on this enclosing rectangle.
    for b, d in product((bmin, bmax), (F(), dmax)):
        x = F(5, 13) * (B - F(4, 5)*b) + k*d
        z = s*d
        assert 0 <= x <= s*w and F(5, 4)*x <= t
        assert (1 - qt.Q)*(w+d) - x - z >= F(4, 5)*(t + b + 2*x + 2*z)
        balance = t + b + 2*x + 2*z - F(5, 4) * ((1 - qt.Q)*w - x)
        assert balance == (F(13, 4)*k + 2*s)*d
        assert 0 <= F(4, 5)*balance <= (1 - qt.Q)*d - z
        for price, debit, mixed in ((1, 0, 0), (0, 1, 0), (0, 0, 1)):
            combo = F(26, 15)*price - F(11, 30)*debit
            assert 120*combo == 208*price - 44*debit
            a = F(13, 4)*mixed - F(5, 4)*combo - debit
            gain = F(5, 13)*a
            credit = s*(2*mixed-debit) + k*a
            via_counts = mixed*balance - debit*(x + z) - F(5, 4)*combo*x
            via_prices = (gain - F(5, 4)*mixed)*B + credit*d + (mixed-F(4, 5)*gain)*b
            assert via_counts == via_prices
    print("Conversion quotas and payment identities hold at all four corners.")


if __name__ == "__main__":
    source.validate()
    plan = pool.schedule(json.loads((pool.ROOT / "four_sixteen.json").read_text()))
    assert len(plan) == 76
    pool.collect(plan, (4, 16))
    print("All 76 states of the four-B sixteen-C schedule are reachable.")
    arithmetic()
    auxiliary_counts()
    quotas()
    print("Structural checks passed. Run verify.py to recompute both rates.")
