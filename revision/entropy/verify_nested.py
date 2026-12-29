"""Exact endpoint checks for the two nested-erasure estimates.

Run with python3 -I -B verify_nested.py.  No floating point or external packages.
"""
from fractions import Fraction as F
from itertools import product


def add(a, b):
    return (a + b) / (1 + a * b)


def main():
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    alpha = F(21, 34)
    r = F(21, 50)
    gap = add(alpha, -r)
    rows = [(add(alpha, gap), add(alpha, -gap)), (gap, -gap)]
    assert rows == [(F(37863, 49862), r), (F(336, 1259), -F(336, 1259))]
    for label, row in zip(("+", "-"), rows):
        high, low = row
        d = high - low
        assert d > F(1, 3)
        assert all(abs(q) < F(76, 100) for q in row)
        def tv(t):
            return 2 * sum(
                ((1 + a * high) * (1 + a * low)) ** 2 * (1 - a * t)
                / (d ** 2 * (1 + a * t) ** 2) for a in (1, -1)
            )
        tv_max = max(map(tv, row))
        kl_max = F(0)
        for y, z, t in product(row, repeat=3):
            c = add(y, z)
            v = add(c, -t)
            ratio = (1 - c * c) / (1 - c * t) ** 2
            assert ratio == (1 - v * v) / (1 - t * t)
            assert abs(v) < F(93, 100)
            kl_max = max(kl_max, ratio)
        assert kl_max < F(234, 100)
        assert tv_max < 33
        print(f"leaf {label}   rows {high} and {low}")
        print(f"  full divergence factor at most {kl_max} < 2.34")
        print(f"  total variation factor at most {tv_max} < 33")
    print("All rational endpoint checks passed")


if __name__ == "__main__":
    main()
