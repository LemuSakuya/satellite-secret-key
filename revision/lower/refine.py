"""Reassign spare B slots and price the additional representative observations.

The caller supplies the transcript it just computed, never a reference file.
All crossing likelihoods and all prices altered in this stage are rebuilt.
"""

from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from math import prod
import json
import re
from contextlib import redirect_stdout
from io import StringIO

import arithmetic as ar
from arithmetic import S, box, down
import chain_price as cp
import combined
import crossed as ex
import cube
import intersect
import minority
import mixed
import pool
import packet
import parity_match as pm
import peer_rows as cues
import quartets as qt
import relay
import substitute

if not __debug__:
    raise RuntimeError("Assertions required")


def bounds(line):
    raw = re.findall(r"\[(-?\d+\.\d+), (-?\d+\.\d+)\]", line)
    data = [(F(a), F(b)) for a, b in raw]
    assert all(0 <= b - a <= F(2, 10**23) for a, b in data)
    return data


def read_stage(transcript):
    """Round benefits down and costs up at the interface between stages."""
    lines = transcript.splitlines()

    def single(label):
        (line,) = (s for s in lines if s.startswith(label))
        return line

    def floor(label):
        raw = single(label).split()[-1]
        assert re.fullmatch(r"0\.\d{22}", raw)
        return F(raw)

    even = floor("Open even after final shift ")
    odd = floor("Open odd before pooling ")
    mixed = floor("Mixed per sample ")
    # The six-term display applies another downward rounding to the
    # 22-decimal interface, which can lose one final decimal unit.
    raw_mixed = floor("Mixed saving using final classes ")
    assert mixed <= raw_mixed <= mixed + F(1, 10**22)
    totals = [bounds(single(f"Class {j} before "))[0] for j in range(11)]
    before = totals[1][0]
    ordinary, _ = [bounds(s)[0] for s in lines if s.startswith("First fee ")]
    improvements = [F()] + [(totals[0][0] - p[1]) / 8 for p in totals[1:]]
    assert min(improvements) >= 0
    # Compare the new class-1 budget with an upper endpoint of the former one.
    gains = [floor(f"Saving per odd quartet in class {k} ") for k in range(11)]
    delta1 = gains[1] + F(1, 10**22) + F(1, S)
    fraction = bounds(single("Original group 1 B supply "))[2]
    assert fraction == (F(1), F(1))
    rows = {}
    for label in ("U", "V"):
        for address in range(1, 9):
            line = single(f"Row 5 {label} case {address} ")
            a = bounds(line)
            assert len(a) == (7 if label == "U" else 6)
            # Only the base continuation, two designation credits, and two
            # peer credits are reused. The old allocated charges are dropped.
            rows[label, address] = (a[0][1], a[1][0], a[2][0], a[3][0], a[4][0])
    return even, odd, mixed, before, min(gains), delta1, rows, (ordinary[0], improvements, gains)


def loss_ceiling(odd, before):
    """Net debit on a primary clean singleton switched to two C positions."""
    clean = qt.projected_entropy(qt.E00, (15, 3, 5)) - qt.projected_entropy(
        qt.E00, (15, 3)
    )
    # In the error branch one bit is always an upper bound.
    gross = (1 - qt.R) * (clean + qt.payoff(qt.SHIFT)) + qt.R
    fee_c_upper = qt.gross(1) - odd
    fee_b_lower = (before - 10 * fee_c_upper) / 8
    assert fee_c_upper > 0 and fee_b_lower > 0
    debit = F(gross.u, S) - fee_b_lower - 2 * odd
    print("B gross before the separate fee", gross)
    print("B fee floor and C fee ceiling", box(fee_b_lower), box(fee_c_upper))
    print("Two-C conversion debit ceiling", box(debit), flush=True)
    return debit


def failed_p(schedule, r):
    """Unconditional fraction of P inputs directly known with error one."""
    rates = tuple(r if role else packet.Q for role in schedule)
    total = F()
    for d in range(16):
        span = intersect.span(intersect.branch(d)[0])
        mass = prod(q if d & (1 << j) else 1 - q for j, q in enumerate(rates))
        total += mass * sum(
            1 for j, role in enumerate(schedule)
            if role and (d & (1 << j)) and (1 << j) in span
        )
    return total / sum(schedule)


def remainder():
    """Second policy for the originally reserved primary singleton class."""
    plan = pool.schedule(json.loads((pool.ROOT / "four_sixteen.json").read_text()))
    assert len(plan) == 76
    top = (4, 16)
    pool.collect(plan, top)
    before, after = mixed.one(qt.second_clean(), plan, top=top, terminal=1)
    saving = (before - after) / top[1]
    print("Four-B sixteen-C separate, mixed and saving", box(before), box(after),
          box(saving), flush=True)
    return saving


def quotas(even, odd, before, delta, delta1, sixteen):
    (f0, f1), (m0, m1), freq = combined.frequencies(4)
    w, t, beta = packet.guarantee(f0, f1, m0, m1, freq)
    z_old = packet.singles(minority.Q, 8)
    z_new = cube.class_law(minority.Q)[1]
    dz = z_new - z_old
    assert 0 < dz < beta
    r = pm.bad(4)
    vmax = 2 * freq * (1 - r - intersect.direct_singletons(r))
    assert 0 < vmax < m1
    # Count all switched odd P positions at their unconditional maximum.
    emax = 4 * freq * r + max(
        2 * beta * v + 2 * dz * (m1 - v) for v in (F(), vmax)
    )
    failed = [failed_p(plan, r) for plan in ((1, 1, 1, 1), packet.A, packet.B)]
    assert min(failed) == failed[0] == intersect.direct_singletons(r)
    emin = 4 * freq * min(failed) + 2 * dz * m1
    assert 0 < emin <= emax
    s = cube.class_law(qt.Q)[1]
    spare = (1 - qt.Q) * w - F(4, 5) * t
    excess = spare - F(4, 5) * emax
    peak = spare - F(4, 5) * emin
    assert 0 < excess <= peak and peak * F(5, 13) <= s * w
    maximum = f0 + 2 * m0 * (1 - ex.Q) + 4 * freq * (1 - r) - w
    assert maximum > 0
    k = (s * w - F(5, 13) * peak) / maximum
    assert k >= 0 and F(13, 5) * (k + s) <= 1 - qt.Q
    debit = loss_ceiling(odd, before)
    # Twelve former blocks supply 96 B and 120 C. Converting 44 of
    # the B inputs leaves 52 B and 208 C, exactly thirteen new blocks.
    combo = F(26, 15) * sixteen - F(11, 30) * debit
    assert combo > delta1
    assigned = F(13, 4) * delta - F(5, 4) * combo - debit
    extra = 2 * delta - debit
    g = F(5, 13) * assigned
    h = s * extra + k * assigned
    reduced = delta - F(4, 5) * g
    assert min(assigned, extra, g, h, reduced) > 0
    adjustment = (g - F(5, 4) * delta) * spare - h * w
    print("Clean singleton shares A and new O", box(s), box(z_new))
    print("Failed P singleton shares", *(box(x) for x in failed))
    print("Additional C floor and ceiling", box(emin), box(emax))
    print("B initially spare and after maximal extra demand", box(spare), box(excess))
    print("Additional even upper limit and conversion coefficient", box(maximum), box(k))
    print("Conversion gains assigned and unassigned", box(assigned), box(extra))
    print("Reassigned class-1 per-C credit", box(combo))
    print("B, extra even and additional C credits", box(g), box(h), box(reduced))
    print("Mixed adjustment and open even payment", box(adjustment), box(even + h))
    print("Extra O and V credits", box(2 * dz * reduced), box(2 * beta * reduced), flush=True)
    return ((f0, f1, m0, m1, freq), adjustment, even + h, reduced,
            2 * dz * reduced, 2 * beta * reduced, (w, combo))


def reassign(profile, inputs):
    # A new terminal value changes which earlier designations are useful.
    original_price, grants, gains = profile
    w, combo = inputs
    # The conversion quotas guarantee a full 5/4 C slots per remaining
    # reserved B. Their identities need not be known at the A comparison.
    fractions = {j: F(1) for j in cube.class_law(qt.Q)}
    updated = list(gains)
    updated[1] = combo
    fee = cube.calculate(qt.Q, [None, qt.first_clean()], grants[:9],
                         assignment=(fractions, updated, grants))
    return w * (original_price - fee)


def odd_octet(opened):
    """Pure O uses the eight-position tree on its own success channel."""
    law, gross, failure = minority.prepare()
    q = minority.Q
    direct = substitute.effective(1, opened)
    hidden = minority.later({})
    assert hidden >= direct
    grants = [F(), hidden - direct]
    basic = ar.group(law)
    peer = basic
    for j in range(2, 9):
        gain = hidden - minority.later(ar.coarse(peer))
        grants.append(min(grants[-1], max(F(), gain)))
        peer = ar.compressed(basic, peer, 64)
    fee = cube.calculate(q, [None, law], grants, verbose=True)
    assert fee > 0
    value = (1 - q) * (F(gross.l, S) - hidden) + q * F(failure.l, S) - fee
    one = qt.head(1, 1)
    fail = ar.terms((a, b, w) for (a, b), w in qt.together(one, one).items())
    rep = (q, (law, fail), (grants[1], F()))
    v = cues.basic_clean(pm.even_head(), True)
    extra = max(F(), hidden - minority.later(ar.coarse(ar.group(v))))
    print("O octet price and net before quota credit", box(fee), box(value))
    print("O peer via V and via O", box(extra), box(grants[2]), flush=True)
    return value, (rep, fee, extra), (grants[2], F())


def parity(even, odd_plus, charges):
    """Use the same two pair probes already valid in the pure P price."""
    value, offer = packet.second(even, odd_plus, charges.copy())
    rep = offer[0]
    clean = pm.even_head()
    bad = relay.odd_head()[0]
    sig0 = ar.compressed(clean, ar.group(rep[1][0]), 16, same=True)
    sig1 = ar.compressed(bad, ar.group(rep[1][1]), 16, same=True)
    gains = (
        max(F(), 2 * (charges[clean] - charges[sig0])),
        max(F(), 2 * (relay.odd_fee(bad) - relay.odd_fee(sig1))),
    )
    print("P pair credits, clean and failed", *(box(v) for v in gains), flush=True)
    return value, offer, gains


def price(schedule, row, rep, extra, other, same, twins):
    def award(k, g, signal):
        if not g:
            return (row, rep)[k // 2][2][k % 2]
        if k == 0:
            if g == (0,):
                return same
            if g == (2,):
                return other
        if k == 2 and g == (0,):
            return extra
        if k >= 2 and g == (k,):
            return twins[k % 2]
        return F()

    return 4 * intersect.heterogeneous(schedule, (row[:2], rep[:2]), award)


def reprice(job):
    signal, recycled, rep, fee, extra, old, bonus, twins = job
    base, c, d, other, same = old
    left, right = ex.group(5, ex.ALL)
    pairs = pm.even_pairs if recycled else lambda g, w, prior: cp.pairs(g, w, prior, True)
    laws = tuple(ar.group(cues.fold(pairs(g, 5, ()), signal)) for g in (left, right))
    row = packet.Q, laws, (c, d)
    first = (price(packet.A, row, rep, extra, other, same, twins) - 2 * fee) / 2
    if recycled:
        terms = (first - bonus,)
        amount = terms[0]
    else:
        assert not bonus
        second = (price(packet.B, row, rep, extra, other, same, twins) - fee) / 3
        terms = first, second
        amount = packet.RATIO * first + (1 - packet.RATIO) * second
    assert min(terms) > 0
    return signal, base + amount, terms


def batch(executor, label, offer, twins, rows, bonus):
    prepared = executor.submit(packet.batch, label == "V", offer, (), bonus).result()
    jobs = [job[:5] + (rows[label, j], bonus, twins) for j, job in enumerate(prepared, 1)]
    results = {}
    for j, (probe, total, terms) in enumerate(executor.map(reprice, jobs), 1):
        print("Refined", label, "case", j, "assigned fees", *(box(t) for t in terms),
              "full continuation", box(total), flush=True)
        results[probe] = total
    assert len(results) == 8
    return results


def captured_odd(opened):
    log = StringIO()
    with redirect_stdout(log):
        result = odd_octet(opened)
    return result, log.getvalue()


def solve(transcript, workers=2):
    even, odd, mixed, before, delta, delta1, rows, profile = read_stage(transcript)
    with ProcessPoolExecutor(max_workers=workers) as executor:
        pure = executor.submit(captured_odd, odd)
        sixteen = executor.submit(remainder).result()
        frequencies, adjust, even, reduced, o_bonus, v_bonus, inputs = quotas(
            even, odd, before, delta, delta1, sixteen
        )
        award = executor.submit(reassign, profile, inputs)
        (o, (rep, fee, extra), twins), report = pure.result()
        print(report, end="")
        o += o_bonus
        offer = rep, fee - o_bonus, extra
        assert offer[1] > 0
        print("Adjusted O price and net", box(offer[1]), box(o), flush=True)
        charges = batch(executor, "V", offer, twins, rows, v_bonus)
        newer = award.result()
        assert newer > mixed and newer + adjust > 0
        print("Reassigned A saving and adjusted mixed term", box(newer),
              box(newer + adjust), flush=True)
        p, offer, twins = executor.submit(parity, even, odd + reduced, charges).result()
        charges = batch(executor, "U", offer, twins, rows, F())
        e = executor.submit(packet.first, even, charges).result()
    result = packet.total(frequencies, newer + adjust, even, odd, e, o, p)
    assert result > F("0.01810")
    return result
