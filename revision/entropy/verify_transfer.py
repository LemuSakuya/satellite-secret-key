"""Fixed-weight KL transfer for the full four-word channel.

The proof is in fixed-transfer.md. All checks are rational, with floating
point used only to print diagnostics.  Run python3 -I -B verify_transfer.py.
"""
import importlib.util
import sys
from fractions import Fraction as R
from itertools import product
from pathlib import Path


sys.dont_write_bytecode = True
if not __debug__:
    raise RuntimeError("Enable Python assertions")

path = Path(__file__).resolve().parents[1] / "network" / "verify_direct.py"
spec = importlib.util.spec_from_file_location("direct_checker", path)
dc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(dc)

ETA = R(1, 12500)
T = R(1, 25000)
assert dc.tau == T and dc.N == 140
assert 112 ** 2 * ETA > 1


def check_cell(l, y, z, j, *, shift=R(0), horizon=T, weight=ETA):
    T, ETA = horizon, weight
    a, u = dc.q[l][y], dc.U[l][y]
    m0, m1 = (
        dc.q[l][1] + (dc.q[l][0] - dc.q[l][1]) * R(i, dc.N)
        for i in (j, j + 1)
    )
    d0, d1 = dc.d[l][j][y]+shift, dc.d[l][j + 1][y]+shift
    v0, v1 = (dc.star(l, m, y, z) for m in (m0, m1))
    assert v0 >= v1
    b = abs(u)
    e = max(abs(u - d * (v - a)) for d, v in product((d0, d1), (v0, v1)))
    A = abs(a) + T * b
    V = max(abs(v0), abs(v1)) + T * e
    M = max(abs(m0), abs(m1))
    D = max(abs(d0), abs(d1))
    assert V < R(".92") and A < R(".77") and T * D < 1
    # The baseline interval bound is the one in the direct comparison.
    err = b * (1 + M) * (m1 - m0)**2 / (12 * (1 - a*a) * (1 - M*M)**2)
    initial = min(dc.row_margin(l, y, z, m0, d0),
                  dc.row_margin(l, y, z, m1, d1)) - err
    hrate = e / (1 - V*V) + b / (1 - A*A)
    field = max(abs(dc.H(dc.q[l][z]) - dc.H(m)) for m in (m0, m1))
    field += T * hrate + dc.tol
    assert field < R(".6")
    # Upper derivative of u C and lower derivative of d/(1-t*d).
    drift = b*b * (1 + A*A + 2*A*field/3) / (1 - A*A)**2
    drift += max(R(0), b * e / (1 - V*V) - b*b) / (3*(1 - A*A))
    min_abs_d = R(0) if d0*d1 <= 0 else min(abs(d0), abs(d1))
    slope = (min_abs_d / (1 + T * D)) ** 2
    margin = initial - T * max(R(0), drift - slope)
    extra = b * field / (3 * (1 - A*A))
    assert margin > R("8.7e-5") * extra and extra > 0
    assert margin - ETA * extra > R("2e-7")
    return margin, extra


def main():
    cells = [check_cell(l, y, z, j) for l, y, z, j in
             product(dc.I, dc.I, dc.I, range(dc.N))]
    print("Exact cell checks", len(cells))
    print("Horizon", T, "fixed weight", ETA)
    print("Minimum ratio of original slack to eta coefficient",
          float(min(m / e for m, e in cells)))
    print("Minimum certified transfer slack",
          float(min(m - ETA * e for m, e in cells)))
    print("Normalized Hamming distance multiplier < 113")
    print("Fixed-weight transfer checks passed")


if __name__ == "__main__":
    main()
