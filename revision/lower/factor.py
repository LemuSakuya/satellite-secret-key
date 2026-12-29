"""Factor a mask family into independent parity and repeated readings."""

from functools import lru_cache
from itertools import product
from math import prod


def components(rows, dual=False):
    universe = 0
    for x in rows:
        universe |= x
    left = universe
    sets = []
    while left:
        part = left & -left
        while True:
            after = part
            for i in range(universe.bit_length()):
                b = 1 << i
                if part & b:
                    linked = 0
                    for x in rows:
                        if x & b:
                            linked |= x
                    after |= (universe ^ linked) if dual else linked
            if after == part:
                break
            part = after
        assert part & left == part
        left ^= part
        sets.append(part)
    return sets


@lru_cache(None)
def transform(rows, powers):
    assert rows and min(rows) > 0
    if len(rows) == 1:
        return (
            "X",
            tuple(sorted(powers[i] for i in range(len(powers)) if rows[0] >> i & 1)),
        )
    parts = components(rows)
    if len(parts) > 1:
        result = []
        for part in parts:
            cell = tuple(x for x in rows if x & part)
            assert all(x & part == x for x in cell)
            result.append(transform(cell, powers))
        return "S", tuple(sorted(result))
    parts = components(rows, True)
    if len(parts) == 1:
        raise ValueError(("irreducible", rows, powers))
    cells = [tuple(sorted(set(x & part for x in rows))) for part in parts]
    assert prod(map(len, cells)) == len(rows)
    assert tuple(sorted(sum(t) for t in product(*cells))) == rows
    return "P", tuple(sorted(transform(cell, powers) for cell in cells))
