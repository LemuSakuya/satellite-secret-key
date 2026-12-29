"""Derive the integer tables from the source and validate the finite schedules."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
import json
from math import prod

import arithmetic as ar
import cube
import factor
import pool
import quartets as qt

if not __debug__:
    raise RuntimeError("Assertions required")


def input_law():
    noise = F(1, 5), F(1, 5), F(3, 20)
    law = Counter()
    for s, a, b, e in product(range(2), repeat=4):
        p = prod(r if f else 1 - r for r, f in zip(noise, (a, b, e), strict=True))
        x, y, z = s ^ a, s ^ b, s ^ e
        law[x, x ^ y, x ^ z] += p / 2
    assert sum(law.values()) == 1
    row = tuple(tuple(200 * law[0, d, n] for n in range(2)) for d in range(2))
    assert row == ((55, 13), (16, 16))
    assert all(law[1, d, n] == law[0, d, n] for d, n in product(range(2), repeat=2))
    # Pair labels are (parity discrepancy, first discrepancy, first error, tie).
    pair = Counter()
    for d, f, n, m in product(range(2), repeat=4):
        pair[d ^ f, d, n, n ^ m] += row[d][n] * row[f][m]
    table = tuple(
        tuple(pair[0, d, j % 2, j // 2] for j in range(4)) for d in range(2)
    )
    assert table == qt.TABLE
    assert tuple(map(sum, table)) == (4624, 1024)
    assert sum(sum(r) for r in table) == 5648
    assert sum(w for key, w in pair.items() if key[0]) == 4352
    # On failure exactly one of the two errors comes from row zero.
    for d, n, t in product(range(2), repeat=3):
        assert pair[1, d, n, t] == 16 * row[0][n ^ (d & t)]
    assert ar.prob(1) == F(4352, 10000)
    assert qt.P == F(1024**4, 4624**4 + 1024**4)
    assert qt.EVEN == (1 + F(225, 353) ** 4) / 2
    assert qt.Q == (2 * F(64, 353) * F(289, 353)) ** 2 / qt.EVEN
    assert qt.R == F(684204032, 7676738689)
    assert qt.T == F(4096, 87617)
    print("Raw and aligned integer tables", ((55, 13), (16, 16)), qt.TABLE)


def masks():
    """Check the public-sign invariant at every node of every observation."""
    count = 0

    def check(rows, H):
        nonlocal count
        count += 1
        assert rows and all((a ^ rows[0]) in H for a in rows)
        if len(rows) == 1:
            return
        pieces = factor.components(rows)
        if len(pieces) > 1:
            for piece in pieces:
                check(tuple(x for x in rows if x & piece), H)
            return
        pieces = factor.components(rows, True)
        assert len(pieces) > 1
        cells = [tuple(sorted({x & piece for x in rows})) for piece in pieces]
        assert tuple(sorted(map(sum, product(*cells)))) == rows
        for cell in cells:
            # Fixing all other choices yields the two public-aligned masks.
            check(cell, H)

    visits = events = 0
    for d in range(256):
        past = []
        for w, kind in cube.PATH[d]:
            if kind == "d":
                continue
            events += 1
            for take in product((0, 1), repeat=len(past)):
                extra = tuple(x for x, flag in zip(past, take, strict=True) if flag)
                H = set(cube.span(cube.DIRECT[d] + extra))
                assert w not in H
                # Work on the original eight coordinates, before any merging.
                clean = tuple(sorted(w ^ x for x in H if not ((w ^ x) & d)))
                minimal = tuple(x for x in clean if not any(y != x and x & y == y for y in clean))
                if minimal:
                    check(minimal, H)
                visits += 1
            past.append(w)
    print("Coded positions, histories and factor nodes", events, visits, count)


def validate():
    input_law()
    masks()
    plans = json.loads((pool.ROOT / "rules.json").read_text())
    assert len(plans) == 2
    for plan in plans:
        pool.collect(pool.schedule(plan), (8, 10))
    print("Mixed schedule sizes", *(len(p) for p in plans), flush=True)


if __name__ == "__main__":
    validate()
