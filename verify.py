"""Reproduce the scalar certificates, with an optional full lower-bound run."""
import argparse
from contextlib import redirect_stdout
import difflib
from fractions import Fraction as F
from io import StringIO
from itertools import product
import json
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
if not __debug__:
    raise RuntimeError("This verifier requires assertions. Disable Python optimization.")
if sys.version_info < (3, 10):
    raise RuntimeError("Python 3.10 or later is required.")
sys.path.insert(0, str(ROOT / "lower"))
import arithmetic as ar  # noqa: E402


def run(name):
    path = ROOT / name
    print("Running", name, flush=True)
    proc = subprocess.run(
        [sys.executable, "-E", "-S", "-B", path.name],
        cwd=path.parent, stdout=subprocess.PIPE, check=True,
    )
    expected = path.with_suffix(".txt").read_bytes()
    if proc.stdout != expected:
        for line in difflib.unified_diff(
            expected.decode().splitlines(), proc.stdout.decode().splitlines(),
            "reference", "replay", lineterm=""
        ):
            print(line)
        raise ValueError(f"Output mismatch for {name}")
    print("  Matched", path.with_suffix(".txt").name)


def prefix(value, digits):
    # Both rational ends of the directed interval must have this decimal prefix.
    scale = 10 ** len(digits.split(".")[1])
    assert F(value.l, ar.S) >= F(digits)
    assert F(value.u, ar.S) < F(digits) + F(1, scale)


def references():
    # Enumerate the source independently of the tabulated conditional law.
    table = [[F(), F()], [F(), F()]]
    errors = (F(1, 5), F(1, 5), F(3, 20))
    for a, b, e in product((0, 1), repeat=3):
        prob = F(1)
        for hit, rate in zip((a, b, e), errors, strict=True):
            prob *= rate if hit else 1 - rate
        table[a ^ e][b ^ e] += prob
    assert table == [[F(55, 100), F(16, 100)], [F(16, 100), F(13, 100)]]
    cmi = ar.box(0)
    for i, j in product(range(2), repeat=2):
        x = table[i][j]
        cmi += ar.lg(x / (sum(table[i]) * sum(row[j] for row in table))) * x
    prefix(cmi, "0.0343913087009891016155")
    print("Conditional mutual information", cmi)

    v, w = (3025, 1430, 169), (256, 512, 256)
    a, b = sum(v), sum(w)
    den = a*a + b*b
    u = [[x*y + r*s for x, r in zip(v, w, strict=True)]
         for y, s in zip(v, w, strict=True)]
    entropy = ar.box(0)
    for i, j in product(range(3), repeat=2):
        x, y = u[i][j], u[2-i][2-j]
        entropy += ar.h(F(x, x+y)) * F(x+y, 2*den)
    rate = (entropy - ar.h(F(b*b, den))) * F(den, 40000*(a+b))
    prefix(rate, "0.00839617095719")
    print("Two rounds of public parity comparisons", rate)


def construction_checks():
    import combined
    import packet
    import pool

    rules = json.loads((ROOT / "lower/rules.json").read_text())
    assert len(rules) == 2
    for plan in rules:
        pool.collect(pool.schedule(plan), (8, 10))
    print("Mixed schedules checked", [len(a) for a in rules])
    report = (ROOT / "lower/fourfold.txt").read_text()
    capture = StringIO()
    with redirect_stdout(capture):
        (f0, f1), (m0, m1), freq = combined.frequencies(4)
        packet.guarantee(f0, f1, m0, m1, freq)
    assert capture.getvalue() in report
    print("Recomputed population frequencies and three strict supply margins")

    # The printed terms are individually rounded down. Their sum can be
    # smaller than the displayed total, which is rounded only after addition.
    lines = report.splitlines()
    names = ("Open even", "Open odd", "Mixed", "Matched even", "Matched odd", "Regrouped")
    printed = F()
    for name, line in zip(names, lines[-7:-1], strict=True):
        label, term = line.split(" per sample ")
        assert label == name
        printed += F(term)
    label = "Combined lower bound "
    assert lines[-1].startswith(label)
    rate = F(lines[-1][len(label):])
    assert rate == F(180724134664912857974, 10**22)
    assert printed <= rate < printed + F(6, 10**22)
    print("Record consistent with six downward-rounded contributions")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true",
                        help="also recompute all construction prices and the final rate")
    args = parser.parse_args()
    references()
    construction_checks()
    for name in ("proof/field_bridge.py", "proof/field_square.py",
                 "alternative/score_quad.py", "alternative/margins.py"):
        run(name)
    if args.full:
        run("lower/fourfold.py")
        print("Full replay passed.")
    else:
        print("Quick replay passed. Use --full to recompute the lower-bound prices.")


if __name__ == "__main__":
    main()
