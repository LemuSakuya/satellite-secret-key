"""Standalone fallback prices for the crossed lower row 10."""

from fractions import Fraction as F
from functools import lru_cache

import arithmetic as ar
import chain_price as cp
import crossed as ex
import cube
import parity_match as pm
import peer_rows as cues
import quartets as qt

PRIORS = ((), (1,), (5,), (5, 1))
Q = 2 * qt.R * (1 - qt.R)
SHARE = cube.class_law(Q)[1]
# These are chosen menu parameters, not previously calculated fees.
ANCHORS = tuple(F(x, 100000) for x in (465, 465, 440, 618, 328, 353, 335, 508))


def index(recycled, prior):
    return 4 * int(recycled) + PRIORS.index(prior)


@lru_cache(None)
def price(recycled, known):
    assert known in PRIORS
    path, _ = ex.group(5, ex.ALL)
    group, _ = ex.group(1, path)
    left, right = ex.group(10, group)
    assert F(ex.weight(right), ex.weight(group)) == Q
    if recycled:
        data = pm.even_pairs(left, 10, known)
        side = pm.even_head()
    else:
        data = cp.pairs(left, 10, known, True)
        side = ar.BLANK
    law = cues.fold(data, side)
    anchor = ANCHORS[index(recycled, known)]
    return cube.calculate(Q, [None, law], [F(), anchor] + [F()] * 7)


def option(p, recycled, prior, clean, bad, alternatives):
    assert p == Q and bad == 0
    assert len(alternatives) == 8
    k = index(recycled, prior)
    # At least the primary clean singleton fraction is designated.
    assert clean >= ANCHORS[k]
    return alternatives[k] - SHARE * (clean - ANCHORS[k])
