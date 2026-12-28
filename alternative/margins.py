"""Check all scalar assumptions of the finite-modulus argument.

Run python3 -I -B margins.py with the sibling file score_quad.py present.
Only exact integers and fractions enter the comparisons.
"""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Assertions must be enabled")

sys.path.insert(0, str(Path(__file__).resolve().parent))
import score_quad as q

ZETA = F(1, 10**10)
CONST_ERROR = F(1, 10**28)
FIELD_ERROR = F(1, 10**9)
I = (0, 1)
PAIRS = tuple(product(I, repeat=2))
C, R = F(9, 25), F(21, 50)
k = R / (1 + C)
p = (1 + C) / 2


def triple(x, y, z):
    return (1 + C*x*y + R*(x+y)*z) / 8


def scalar_star():
    """Compute the oriented scalar three-word table directly from the source."""
    assert (q.C, q.R, q.ALPHA, q.E) == (C, R, 2*k, [1, -1])
    u = C*C + (1-C*C)**2*k*k/(1-R*R)
    assert q.END_OVERLAP == u and q.P == (1+u)/2
    assert q.PROB == [q.P, 1-q.P] and q.MU == [R/q.P, 0]
    assert q.BRIDGE_WEIGHT == [1, F(".76566")]
    assert q.RHO == [F(".65443"), q.P*(R/q.P-F(".65443"))/((1-q.P)*F(".76566"))]
    mass = {}
    for l, y in PAIRS:
        x2, y1 = 1-2*l, 1-2*y
        # Sum the two-child star at first child +1, then include reflection.
        table = {}
        for z in (-1, 1):
            parent = (1 + R*y1*z) / 4
            table[z] = 2*triple(1,y1,z)*triple(x2,y1,z)/parent
        mass[l,y] = sum(table.values())
        assert mass[l,y] == q.XZ[l,y] > 0
        assert (table[1] - table[-1])/mass[l,y] == q.Q[l,y]
    for y in I:
        assert sum(mass[l,y] for l in I) == [p,1-p][y]
    return mass


def endpoints(mass, velocity):
    """Prove strict endpoint signs with the rounding error included."""
    mean = []
    bounds = []
    for y in I:
        weights = [mass[l,y]/[p,1-p][y] for l in I]
        avg = sum(weights[l]*velocity[l,y] for l in I)
        mean.append(avg)
        a = k*(1+q.E[y])
        assert a == q.ALPHA*(1-y) == sum(weights[l]*q.Q[l,y] for l in I)
        for l in I:
            row, g = q.Q[l,y], velocity[l,y]
            derivative = g*(q.ah(row)-q.ah(a)) - avg*(row-a)/(1-a*a)
            bound = -derivative - 2*abs(g)*CONST_ERROR
            assert bound > ZETA
            bounds.append(bound)
    assert p*mean[0] + (1-p)*mean[1] == 0 and mean[0] < -ZETA
    return min(bounds)


def bernstein_bounds():
    """The maximum absolute coefficient bounds a Bernstein polynomial."""
    assert set(q.D_RAW) == set(q.J_RAW) == set(q.BOUNDS) == set(PAIRS)
    assert set(q.K_RAW) == set(product(I, repeat=3))
    assert all(len(a) == 2 for a in q.D_RAW.values())
    assert all(len(a) == 5 for a in q.J_RAW.values())
    assert all(len(a) == 6 for a in q.K_RAW.values())
    assert max(abs(v) for v in q.A+q.B+list(q.U.values())) < 1
    assert max(abs(t) for a in q.D_RAW.values() for t in a) < q.UNIT
    assert min(q.S) >= 0 and sum(q.S) == 1 and 0 <= q.W < 2
    jmax = max(F(abs(t), q.UNIT) for a in q.J_RAW.values() for t in a)
    assert jmax < 4 < 10**3
    for y,z in PAIRS:
        assert q.q0(y,z) == -q.q0(1-y,1-z)
        assert abs(q.q0(y,z)) < F(".8")
        lo, hi = q.BOUNDS[y,z]
        assert -F(".92") <= lo < hi <= F(".92")
        for l in I:
            left, right = q.Q[l,1], q.Q[l,0]
            assert -F(".8") < left < q.MU[l] < right < F(".8")
            assert lo <= q.v(l,y,z,right) <= q.v(l,y,z,left) <= hi
    print("Absolute bound on every J:", jmax)
    print("All scalar coefficient bounds, centers and closed domains verified")


def certificate_slack():
    """Undo the two positive scalings used by the continuous verifier."""
    assert q.ERR == F(1, 10**6) > ZETA
    assert 7*(F(1,10**31) + F(1,3)**71*F(9,8)/71) < CONST_ERROR
    z = F(".43")
    assert z**25/(25*(1-z)) + CONST_ERROR < FIELD_ERROR
    # The factors 1-Tm and 1-m^2 are at most 2 and 1, respectively.
    assert 24*FIELD_ERROR + 100*CONST_ERROR < F(1,10**7)
    slack = (q.ERR - 24*FIELD_ERROR - 100*CONST_ERROR)/2
    assert slack > F(4,10**7) > ZETA
    assert sum(q.PROB[l]*q.A[l] for l in I) > F(3,10**5) > ZETA
    print("d - g C > 1/1000000 over every row and interval")
    print("Pointwise and aggregated slack each > 4/10000000")
    print("Weighted intercept > 3/100000")


def main():
    mass = scalar_star()
    bernstein_bounds()
    print("Scalar star table agrees with both row conventions")
    bridge = {(l,y): q.BRIDGE_WEIGHT[l]*(q.RHO[l]-q.Q[l,y]) for l,y in PAIRS}
    for label, velocity in (("Perturbation", q.U), ("Bridge", bridge)):
        floor = (10**12*endpoints(mass,velocity))//1
        assert F(floor,10**12) > ZETA
        print(label, "drift = 0, endpoint margin at least", F(floor,10**12))
    # Re-run the continuum proof, including every dyadic row and closed box.
    q.main()
    certificate_slack()
    print("All section 1 scalar hypotheses hold for zeta =", ZETA)


if __name__ == "__main__":
    main()
