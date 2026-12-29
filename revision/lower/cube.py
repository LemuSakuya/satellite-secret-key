"""Eight-input discussion using two overlapping masks and conditional peeling."""

from collections import Counter
from functools import lru_cache

import arithmetic as ar
import intersect
import factor
import pricing
from arithmetic import F, S, box

if not __debug__:
    raise RuntimeError("Assertions required")

UNITS = tuple(1 << i for i in range(8))


def bit(x, w):
    return (x & w).bit_count() & 1


def half(d, u):
    """Process four coordinates once their parity is shared."""
    if bit(d, 15 * u):
        a, b = (u, 4 * u) if bit(d, 3 * u) else (4 * u, u)
        return [(3 * u, "d"), (a, "d"), (b, "h")]
    if bit(d, 3 * u):
        return [(3 * u, "h"), (u, "d"), (4 * u, "d")]
    return [(3 * u, "h"), (5 * u, "h"), (u, "d" if bit(d, 5 * u) else "h")]


def route(d):
    path = [(255, "d")]
    if bit(d, 255):
        return path + [(15, "d")] + half(d, 1) + half(d, 16)
    path.append((15, "h"))
    if bit(d, 15):
        return path + half(d, 1) + half(d, 16)
    path.append((51, "h"))
    path.append((3, "d" if bit(d, 51) else "h"))
    for u in (1, 4, 16, 64):
        path.append((u, "d" if bit(d, 3 * u) else "h"))
    return path


@lru_cache(None)
def span(rows):
    result = [0]
    for w in rows:
        assert w not in result
        result.extend([w ^ k for k in result])
    return tuple(sorted(result))


def witness(d, H, i):
    assert not d & i
    return min((w.bit_count() for w in H if w & i and not w & d), default=0)


PATH = tuple(route(d) for d in range(256))
DIRECT = tuple(tuple(w for w, kind in path if kind == "d") for path in PATH)
assert all(
    len(path) == 8 and len(span(tuple(w for w, k in path))) == 256 for path in PATH
)


def class_law(q):
    mass = Counter()
    for d in range(256):
        p = q ** d.bit_count() * (1 - q) ** (8 - d.bit_count()) / 8
        H = span(DIRECT[d])
        for i in UNITS:
            if not d & i:
                mass[witness(d, H, i)] += p
    assert sum(mass.values()) == 1 - q
    return mass


def dyadic(parts):
    """Reduce a labelled mixture to a symmetric channel with bounded masses."""
    m = 1 << 80
    weights = sum(w for w, _ in parts)
    rows = []
    left = m
    for w, law in parts:
        scale = w * m / (weights * ar.volume(law))
        for x, y, n in law:
            k = n * (x + y) * scale.numerator // scale.denominator
            if k:
                r = m * (x - y) // (x + y)
                rows.append((m + r, m - r, k))
                left -= k
    assert 0 <= left < m
    if left:
        rows.append((m, m, left))
    result = ar.terms(rows)
    assert ar.volume(result) == 2 * m * m
    return result


def ignored(*unused):
    return F()


def calculate(
    q, powers, credits, verbose=False, assignment=None
):
    assert len(credits) == 9 and credits[0] == 0
    assert all(a >= b >= 0 for a, b in zip(credits[1:], credits[2:]))
    mass = tuple(
        q ** d.bit_count() * (1 - q) ** (8 - d.bit_count()) for d in range(256)
    )
    assert sum(mass) == 1
    own = ar.group(powers[1])

    @lru_cache(None)
    def repeated(k):
        return own if k == 1 else ar.compressed(own, repeated(k - 1), 128, same=True)

    @lru_cache(None)
    def component(counts):
        if len(counts) == 1:
            return repeated(counts[0])
        return ar.compressed(repeated(counts[0]), component(counts[1:]), 64)

    @lru_cache(None)
    def factored(expr):
        if not expr:
            return ar.BLANK
        kind, parts = expr
        if kind == "X":
            return component(parts)
        if len(parts) == 1:
            return factored(parts[0])
        a = factored(parts[0])
        b = factored((kind, parts[1:]))
        if kind == "P":
            return ar.compressed(a, b, 64)
        assert kind == "S"
        return ar.compressed(a, b, 128, same=True)

    @lru_cache(None)
    def entropy(counts):
        return F(ar.channel(component(counts))[0].u, S)

    @lru_cache(None)
    def observation(d, H, w):
        # Parallel columns can be combined as repeated signals, after
        # subtracting public differences and discarding known positions.
        classes = []
        for i in UNITS:
            if i in H:
                continue
            for j, mask in enumerate(classes):
                if (i ^ (mask & -mask)) in H:
                    classes[j] |= i
                    break
            else:
                classes.append(i)
        counts = [(v & ~d).bit_count() for v in classes]
        active = sum(1 << i for i, n in enumerate(counts) if n)
        choices = {sum(bit(v ^ w, c) << i for i, c in enumerate(classes)) for v in H}
        assert 0 not in choices
        choices = sorted(x for x in choices if x & active == x)
        minimal = [
            x for x in choices if not any(y != x and y & x == y for y in choices)
        ]
        return factor.transform(tuple(minimal), tuple(counts)) if minimal else ()

    def direct(d):
        H = span(DIRECT[d])
        groups = [v for v in H if v and not any(u != v and u and u & v == u for u in H)]
        assert sum(groups) == 255 and span(tuple(groups)) == H
        return sum(F(1) if d & u else entropy((1,) * u.bit_count()) for u in groups)

    @lru_cache(None)
    def terminal(d, H):
        initial = span(DIRECT[d])
        grant = F()
        for u in UNITS:
            if d & u:
                continue
            h = witness(d, H, u)
            if assignment is None:
                grant += credits[h]
                continue
            g = witness(d, initial, u)
            assert not g or 1 <= h <= g
            fractions, savings, rich = assignment
            j = h
            if h == 2:
                peers = sum(v != u and not (d & v) and (u ^ v) in H for v in UNITS)
                assert 1 <= peers <= 3
                if peers > 1:
                    j = peers + 7
            grant += rich[j] + F(5, 4) * fractions[g] * savings[j]
        return -grant

    @lru_cache(None)
    def price(p, left, right, c, d, variant):
        parts = tuple([(w, factored(sig)) for sig, w in part] for part in (left, right))
        ordinary = pricing.multiple(p, *[ar.mix(data) for data in parts], c, d)
        if variant:
            channels = tuple(dyadic(data) for data in parts)
            enhanced = intersect.primary(p, channels, (c, d), ignored)
            if verbose:
                print("Nested option", box(p), box(ordinary), box(enhanced), flush=True)
            return min(ordinary, enhanced)
        return ordinary

    @lru_cache(None)
    def node(D, index, G):
        vol = sum(mass[d] for d in D)
        if index == 8:
            assert len(D) == 1
            d = D[0]
            return terminal(d, span(DIRECT[d] + G))
        w, role = PATH[D[0]][index]
        assert all(PATH[d][index] == (w, role) for d in D)
        a, b = tuple(tuple(d for d in D if bit(d, w) == z) for z in (0, 1))
        p = sum(mass[d] for d in b) / vol
        first = node(a, index + 1, G)
        last = node(b, index + 1, G)
        future = (1 - p) * first + p * last
        if role == "d":
            return future
        x = max(F(), first - node(a, index + 1, G + (w,)))
        y = max(F(), last - node(b, index + 1, G + (w,)))

        def signal(part):
            out = Counter()
            total = sum(mass[d] for d in part)
            for d in part:
                out[observation(d, span(DIRECT[d] + G), w)] += mass[d] / total
            assert sum(out.values()) == 1
            return tuple(sorted(out.items()))

        assert 0 < p < F(1, 2)
        choice = w in (15, 51)
        return future + price(p, signal(a), signal(b), x, y, choice)

    raw = sum(mass[d] * direct(d) for d in range(256))
    extra = node(tuple(range(256)), 0, ())
    result = (raw + extra) / 8
    if verbose:
        print("Direct and coded charges per input", box(raw / 8), box(extra / 8))
        print("Distinct calls", price.cache_info().misses)
        print("First fee", box(result), flush=True)
    return result
