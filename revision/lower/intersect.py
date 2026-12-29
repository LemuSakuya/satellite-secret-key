"""Four-input status code with two intersecting parity tests."""

from fractions import Fraction as F
from functools import lru_cache

from math import prod
import arithmetic as ar
import pricing as pub
import pool
from arithmetic import S, box

if not __debug__:
    raise RuntimeError("Enable assertions")


def bit(d, mask):
    return (d & mask).bit_count() % 2


def branch(d):
    # Return the direct rows followed by the ordered coded rows.
    if bit(d, 15):
        single = 1 if bit(d, 3) else 4
        return (15, 3, single), (5 ^ single,)
    if bit(d, 3):
        return (15, 1, 4), (3,)
    if bit(d, 5):
        return (15, 1), (3, 5)
    return (15,), (3, 5, 1)


def span(rows):
    out = (0,)
    for w in rows:
        assert w not in out
        out += tuple(w ^ u for u in out)
    return tuple(sorted(out))


def elements(h):
    return tuple(i for i in (1, 2, 4, 8) if i & h)


def direct_singletons(q):
    p = F()
    for d in range(16):
        known = span(branch(d)[0])
        w = q ** d.bit_count() * (1 - q) ** (4 - d.bit_count())
        p += w * sum(i in known and not d & i for i in elements(15)) / 4
    s = 1 - q
    assert p == q * s * (q * q + s * s) + F(5, 4) * q * q * s * s
    return p


DEPTH = 3


def heterogeneous(kinds, entries, benefit, verbose=False, depth=DEPTH):
    """Price a fixed code at this prior, including subsequent savings."""
    initial = tuple(ar.group(w) for q, channels in entries for w in channels)
    assert len(kinds) == 4

    def label(d, i):
        return 2 * kinds[i.bit_length() - 1] + bit(d, i)

    labels = [branch(d) for d in range(16)]
    for h, r in labels:
        assert len(span(h + r)) == 16
    mass = [
        prod(
            q if d >> j & 1 else 1 - q
            for j, (q, _) in enumerate(entries[k] for k in kinds)
        )
        for d in range(16)
    ]
    assert sum(mass) == 1

    @lru_cache(None)
    def joint(x, y):
        return ar.compressed(x, y, 128, same=True)

    @lru_cache(None)
    def parity(x, y):
        return ar.compressed(x, y, 64)

    @lru_cache(None)
    def signal(g):
        if len(g) == 1:
            return initial[g[0]]
        return parity(initial[g[0]], signal(g[1:]))

    def traits(d, w):
        return tuple(sorted(label(d, i) for i in elements(w)))

    def observation(d, mask):
        assert mask
        return signal(traits(d, mask))

    def direct_fee(d):
        known = span(labels[d][0])
        minimal = [
            k
            for k in known
            if k and not any(x and x != k and x & k == x for x in known)
        ]
        assert sum(minimal) == 15 and span(minimal) == known
        return sum(F(ar.channel(observation(d, k))[0].u, S) for k in minimal)

    def terminal(d, public):
        rows = span(labels[d][0] + public)
        singles = sum(i for i in elements(15) if i in rows)
        saving = F()
        for i in elements(15):
            if i in rows:
                saving += benefit(label(d, i), (), None)
                continue
            # Only unmarked members can supply observations at the next level.
            candidates = [F()]
            for w in rows:
                if w & i and not w & singles:
                    outside = w ^ i
                    candidates.append(
                        benefit(
                            label(d, i), traits(d, outside), signal(traits(d, outside))
                        )
                    )
            saving += max(candidates)
        return -saving

    def observed(d, public, w):
        rows = span(labels[d][0] + public)
        assert w not in rows
        # Every alternate mask in w+rows is a reading of the same bit.
        choices = [w ^ h for h in rows]
        # For a known partition into two pairs, w may need one member of
        # each pair. Use both observations on each of the two selected bits.
        if len(rows) == 4 and all(k.bit_count() == 2 for k in choices):
            low = next(k for k in rows if k.bit_count() == 2)
            measures = []
            for subset in (low, low ^ 15):
                i, j = elements(subset)
                measures.append(joint(observation(d, i), observation(d, j)))
            return parity(*measures)
        # In the remaining cases use all minimal disjoint masks.
        disjoint = [
            k for k in choices if not any(x != k and x & k == x for x in choices)
        ]
        used = 0
        result = None
        for k in disjoint:
            assert not used & k
            used |= k
            law = observation(d, k)
            result = law if result is None else joint(result, law)
        assert result
        return result

    @lru_cache(None)
    def cost(group, index, public):
        vol = sum(mass[d] for d in group)
        if all(len(labels[d][1]) == index for d in group):
            return sum(mass[d] * terminal(d, public) for d in group) / vol
        (w,) = {labels[d][1][index] for d in group}
        branches = [tuple(d for d in group if bit(d, w) == z) for z in (0, 1)]
        p = sum(mass[d] for d in branches[1]) / vol
        assert 0 < p < F(1, 2)
        samples, laws, continuation, grants = [], [], [], []
        for part in branches:
            samples.append([(mass[d], observed(d, public, w)) for d in part])
            laws.append(ar.mix(samples[-1]))
            a = cost(part, index + 1, public)
            b = cost(part, index + 1, public + (w,))
            continuation.append(a)
            grants.append(max(F(), a - b))
        rate = pub.multiple(p, *laws, *grants)
        # Resolve this coded question by four independent copies of its
        # enclosing address. Only individual designations pass back to it.
        inner = None
        if depth and w == 3 and p < F(2, 5):
            inner = depth - 1
        elif depth == DEPTH and w == 5 and public and p > F(17, 100):
            inner = 0
        if inner is not None:
            from cube import dyadic, ignored

            channels = tuple(dyadic(data) for data in samples)
            rate = min(rate, primary(p, channels, grants, ignored, depth=inner))
        if verbose:
            print(
                "Status",
                w,
                "group",
                group,
                "known",
                public,
                "fee",
                box(rate),
                flush=True,
            )
        return (1 - p) * continuation[0] + p * continuation[1] + rate

    direct = sum(mass[d] * direct_fee(d) for d in range(16))
    groups = [tuple(d for d in range(16) if not bit(d, 15))]
    for known in (1, 4):
        for z in (0, 1):
            groups.append(
                tuple(
                    d
                    for d in range(16)
                    if labels[d][0] == (15, 3, known) and bit(d, known) == z
                )
            )
    assert sorted(sum(groups, ())) == list(range(16))
    other = sum(sum(mass[d] for d in group) * cost(group, 0, ()) for group in groups)
    if verbose:
        print("Direct per input", box(direct / 4))
        print("Auxiliary less continuation savings", box(other / 4), flush=True)
    return (direct + other) / 4


def primary(q, channels, credits, additional, depth=DEPTH):
    def grant(z, g, signal):
        if not g:
            return credits[z]
        return additional(z, len(g) - sum(g), sum(g), signal)

    return heterogeneous((0, 0, 0, 0), ((q, channels),), grant, depth=depth)


def price(schedule, row, rep, other, row_grant, same):
    def award(k, g, signal):
        if not g:
            return (row, rep)[k // 2][2][k % 2]
        if k == 0:
            if g == (0,):
                return same
            if g == (2,):
                return row_grant
        if k == 2 and g == (0,):
            return other
        return F()

    return 4 * heterogeneous(schedule, (row[:2], rep[:2]), award, depth=DEPTH)


def mass_single(schedule, x, p):
    total = F()
    for d in range(16):
        h = span(branch(d)[0])
        w = prod(
            q if d >> j & 1 else 1 - q
            for j, q in enumerate(p if t else x for t in schedule)
        )
        total += w * sum(
            1
            for j, t in enumerate(schedule)
            if t and not (d >> j & 1) and (1 << j) in h
        )
    return total / sum(schedule)
