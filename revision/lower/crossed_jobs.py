"""Enumerate the 16 distinct observation inputs of the two crossed trees."""

from itertools import product

import arithmetic as ar
import chain_price as cp
import crossed as ex
import intersect as st
import parity_match as pm
import peer_rows as cues
import relay


def peer_labels():
    """All admissible other positions in a witness for a successful P."""
    labels = set()
    for d in range(16):
        direct, coded = st.branch(d)
        for flags in product(range(2), repeat=len(coded)):
            extra = tuple(w for w, f in zip(coded, flags, strict=True) if f)
            rows = st.span(direct + extra)
            singles = sum(i for i in st.elements(15) if i in rows)
            for i in st.elements(15):
                if i & (d | singles):
                    continue
                for w in rows:
                    if i & w and not singles & w:
                        labels.add(tuple(sorted(st.bit(d, u) for u in st.elements(w ^ i))))
    return sorted(labels)


def u_inputs():
    tab = cp.pairs(ex.ALL, ex.A, (), False)
    law = ar.terms((a, b, n) for (a, b), n in tab.items())
    initial = ar.group(law)
    peer = initial
    yield ar.BLANK
    for k in range(1, 8):
        yield ar.terms((a, b, n) for (a, b), n in ar.coarse(peer).items())
        if k < 7:
            peer = ar.compressed(initial, peer, 64)


def v_inputs(sibling):
    odd, _ = relay.odd_head()
    upper = [ar.group(pm.power(channel, 2)) for channel in (sibling, odd)]
    yield sibling
    for label in peer_labels():
        law = upper[label[-1]]
        for k in reversed(label[:-1]):
            law = ar.compressed(upper[k], law, 64)
        yield ar.compressed(sibling, law, 16, same=True)
    u = ar.group(cues.basic_clean(ar.BLANK, False))
    yield ar.compressed(sibling, u, 16, same=True)
