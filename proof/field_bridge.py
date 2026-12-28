"""Directed constants for the three-vertex experiment in the paper, first perturbation."""
from fractions import Fraction as F

from intermediary_optimum import R as r, K, C as c, atanh
from parity_lift import LN2, box

if not __debug__:
    raise RuntimeError("Assertions required")


def main():
    a = 2*K
    u = c*c+(1-c*c)**2*K*K/(1-r*r)
    P, Q = (1+u)/2, (1-u)/2
    gamma = r/P
    rho, w = F("0.65443"), F("0.76566")
    d = gamma-rho
    ell = P*d/(Q*w)
    print("Sibling correlation", box(u))
    print("Common-sign response", box(gamma))
    print("Agreement displacement", box(d))
    print("Disagreement target", box(ell))
    assert 0 < rho < gamma < 1 and 0 < ell < 1 and 0 < w < 1

    def field(first, second):
        a0, a1 = first, second
        plus = (1+K*(1+a0))*(1+K*(1+a1))/(1+r)
        minus = (1-K*(1+a0))*(1-K*(1+a1))/(1-r)
        return (plus-minus)/(plus+minus)

    # X1 positive. Fix Y, then vary X2. In the second row reflect
    # all signs relative to Y to use the same field formula.
    fields = [(field(1, -1), field(1, 1), a),
              (-field(-1, 1), -field(-1, -1), F(0))]
    avg = 0
    for tag, (low, high, m) in enumerate(fields):
        assert -1 < low < m < high < 1
        q = (m-low)/(high-low)
        dl, dh = w*(ell-low), rho-high
        dm = q*dh+(1-q)*dl
        print("Case", tag+1, "rows", box(low), box(high), "prior", box(q))
        print("Effective displacement", box(dm))
        avg += dm * ((1+c)/2 if tag == 0 else (1-c)/2)
        assert dm < 0 if tag == 0 else dm > 0
        for x, dx in [(low, dl), (high, dh)]:
            val = (atanh(x)-atanh(m))*dx - (x-m)*dm/(1-m*m)
            print("Endpoint derivative", val)
            assert val.u < 0
    assert avg == 0

    # 2w(1-ell*x)/(1-x^2) >= coefficient, and the analogous
    # inequality with weight one and target rho.
    coef = F("1.52931")
    for weight, target in [(w, ell), (F(1), rho)]:
        assert coef > weight
        assert (coef-weight)**2 < weight**2*(1-target**2)
    bound = P*d*(2*atanh(r)-atanh(gamma))/coef
    print("Uniform curvature coefficient", box(coef))
    print("Excess bound (nats)", bound)
    print("Excess bound (bits)", bound/LN2)
    assert bound.u < box("0.00067115").l and (bound/LN2).u < box("0.00096828").l


if __name__ == "__main__":
    main()
