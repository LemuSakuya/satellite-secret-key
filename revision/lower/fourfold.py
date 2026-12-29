"""Recompute the complete budget from the three crossover probabilities."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from contextlib import redirect_stdout
from io import StringIO
import gc

import arithmetic as ar
from arithmetic import F, S, box, down
import cube
import pool
import mixed
import packet
import quartets as qt
import residual
import source
import tenth

if not __debug__:
    raise RuntimeError("Assertions required")


def open_rates():
    profile = []

    def first_test(q, powers, credits):
        fee = cube.calculate(q, powers, credits, verbose=True)
        profile.extend([fee, credits])
        return fee

    even, odd = residual.opened(evaluate=first_test)
    shift = qt.payoff(qt.SHIFT) - qt.payoff(F())
    even += qt.EVENT / qt.EVEN * F(shift.l, S)
    print("Open even after final shift", down(box(even)))
    print("Open odd before pooling", down(box(odd)))
    return even, odd, *profile


def stage(name):
    # Output from independent workers is serialized in a fixed order.
    log = StringIO()
    with redirect_stdout(log):
        if name == "open":
            value = open_rates()
        elif name[0] == "b":
            h, before, after, saving = mixed.estimate(int(name[1:]))
            value = saving, before
            print("Class", h, "before", box(before), "after", box(after))
            print("Saving per odd quartet in class", h, down(box(saving)))
        else:
            assert name[0] == "t"
            i = int(name[1])
            recycled, prior = i >= 4, tenth.PRIORS[i % 4]
            value = tenth.price(recycled, prior)
            print("Mask 10 regrouped", int(recycled), "prior", sum(prior),
                  "anchor", tenth.ANCHORS[i], "fee", box(value))
    ar.channel.cache_clear()
    ar.parity.cache_clear()
    ar.shared.cache_clear()
    ar.compressed.cache_clear()
    gc.collect()
    return name, value, log.getvalue()


def batch(executor, recycled, offer, alternatives, bonus):
    jobs = executor.submit(packet.batch, recycled, offer, alternatives, bonus).result()
    charges = {}
    for answer in executor.map(packet.quote, jobs):
        probe, charge, base, grants, other, same, terms = answer
        charges[probe] = charge
        print("Row 5", "V" if recycled else "U", "case", len(charges),
              "base", box(base), "credits", *(box(x) for x in grants),
              "other and same", box(other), box(same),
              "allocated charges", *(box(x) for x in terms), flush=True)
    assert len(charges) == 8
    return charges


def packets(executor, values):
    even, odd, fee, grants = values["open"]
    savings, original = zip(*(values[f"b{i}"] for i in range(11)), strict=True)
    assert pool.TOP == (8, 10)
    for h, credit in enumerate(grants):
        assert original[h] + 8 * credit == original[0]
    grants = grants + [(original[0] - original[j]) / 8 for j in (9, 10)]
    assert grants[2] <= grants[9] <= grants[10] <= grants[1]
    assert min(savings) > F(3, 1000) and min(savings) == min(savings[:9])
    alternatives = tuple(values[f"t{i}"] for i in range(8))
    print("Clean singleton probability at mask 10", box(tenth.SHARE), flush=True)
    frequencies, gain, bonus = executor.submit(packet.allocation, savings, fee, grants).result()
    # Backward pricing has a directed decimal interface. All entering
    # reward budgets are rounded down and the local alternate fees up.
    args = (frequencies, F(down(box(gain))), F(down(box(even))), F(down(box(odd))),
            F(down(box(min(savings)))), F(box(bonus).l * 10**23 // S, 10**23),
            tuple(F(ar.ceildiv(box(x).u * 10**23, S), 10**23) for x in alternatives))
    return finish(executor, *args)


def finish(executor, frequencies, gain, even, odd, delta, bonus, alternatives):
    o, offer = executor.submit(packet.odd, odd).result()
    charges = batch(executor, True, offer, alternatives, bonus)
    p, offer = executor.submit(packet.second, even, odd + delta, charges).result()
    charges = batch(executor, False, offer, alternatives, F())
    e = executor.submit(packet.first, even, charges).result()
    return packet.total(frequencies, gain, even, odd, e, o, p)


def solve(workers=2):
    source.validate()
    order = ["open", "b1", "b2", "t0", "b0", "t4", "b3", "t1", "b4",
             "t5", "b5", "t2", "b6", "t6", "b7", "t3", "b8", "t7", "b9", "b10"]
    values = {}
    with ProcessPoolExecutor(max_workers=workers) as executor:
        for key, value, log in executor.map(stage, order):
            print(log, end="", flush=True)
            values[key] = value
        result = packets(executor, values)
    assert result > F("0.01810")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, choices=(1, 2), default=2)
    solve(parser.parse_args().workers)
