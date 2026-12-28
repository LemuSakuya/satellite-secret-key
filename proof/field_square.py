"""Integer checks for the four-cycle certificate in the paper, four-vertex test."""
from fractions import Fraction as R
from functools import lru_cache
from itertools import product
from math import comb
from pathlib import Path

from parity_lift import box, S
from intermediary_optimum import atanh as H, R as r, C as c, K as k

if not __debug__:
    raise RuntimeError("Run without -O")

IND = (0, 1)
SIGNS = (1, -1)
u = c*c+(1-c*c)**2*k*k/(1-r*r)
P = (1+u)/2
mass = (P, 1-P)
mu = (r/P, R(0))
hr = H(r)
kap = H(2*k)/2
TOL = R(1, 10**8)


def mean(l, y):
    # The first child has oriented sign +. In the second edge
    # the observed leaf is positive for l=0 and negative for l=1.
    x, b = SIGNS[l], SIGNS[y]

    def weight(z):
        return (1+k*(1+b)*z)*(1+k*(x+b)*z)/(1+r*b*z)

    return (weight(1)-weight(-1))/(weight(1)+weight(-1))


h = [[mean(l, y) for y in IND] for l in IND]
assert h[0][1] == r and h[1][0] == -h[1][1]
positive = [(mu[l]-h[l][1])/(h[l][0]-h[l][1]) for l in IND]
prior = [[q, 1-q] for q in positive]
marg = [[mass[l]*prior[l][y] for y in IND] for l in IND]


def rho(l, y, z):
    x, w = h[l][y], h[l][z]
    return (x+w)/(1+x*w)


def star(l, m, y, z):
    g = rho(l, y, z)
    return (g-m)/(1-g*m)


def qref(y, z):
    out = []
    for l, flip in product(IND, repeat=2):
        a, b = y ^ flip, z ^ flip
        w = mass[l]*prior[l][a]*prior[l][b]*(1+(h[l][a]-mu[l])*(h[l][b]-mu[l])/(1-mu[l]**2))
        out.append((w, SIGNS[flip]*star(l, mu[l], a, b)))
    return sum(w*v for w, v in out)/sum(w for w, v in out)


q0 = [[qref(y, z) for z in IND] for y in IND]
assert q0[0][0] == -q0[1][1] and q0[0][1] == q0[1][0] == 0


class Poly:
    """Polynomials with outward interval coefficients in the local coordinate."""
    def __init__(self, *vals):
        self.a = [box(v) for v in vals]

    def __add__(self, other):
        b = other.a if isinstance(other, Poly) else [box(other)]
        m = max(len(b), len(self.a))
        x = self.a+[box(0)]*(m-len(self.a))
        for j, v in enumerate(b):
            x[j] = x[j]+v
        return Poly(*x)

    __radd__ = __add__

    def __neg__(self):
        return Poly(*(-x for x in self.a))

    def __sub__(self, other):
        return self+(-other)

    def __rsub__(self, other):
        return (-self)+other

    def __mul__(self, other):
        if not isinstance(other, Poly):
            return Poly(*(x*other for x in self.a))
        out = [box(0)]*(len(self.a)+len(other.a)-1)
        for j, x in enumerate(self.a):
            for i, y in enumerate(other.a):
                out[j+i] = out[j+i]+x*y
        return Poly(*out)

    __rmul__ = __mul__

    def bern(self):
        d = len(self.a)-1
        return [sum(self.a[j]*R(comb(i, j), comb(d, j)) for j in range(i+1))
                for i in range(d+1)]


def line(a, b):
    return Poly(a, b-a)


def heat(s0, s1, s2, y, z):
    if y == z:
        return s0+s1, (s0-s1)*SIGNS[y]
    return s2, R(0)


@lru_cache(None)
def row_h(x):
    return H(x)


def compare(v, q):
    if v == q:
        return box(q/(1-q*q))
    delta = row_h(v)-row_h(q)
    sign = 1 if v > q else -1
    return box(1/(v-q))-box(sign)/(sign*delta*(1-q*q))


# The degree of the polynomial in m is at most four before
# replacing H(m) by its secant. The interval bound is uniform.
def cell(l, x, y, d0, d1, K0, K1, params):
    U, rates, weight, a, b = params
    m = line(x, y)
    den = 1-m*m
    v = R(1) if l == 0 else R("0.76566")
    target = R(".65443") if l == 0 else P*(mu[0]-R(".65443"))/((1-P)*v)
    M = mu[l]
    T0 = v*(M-target)*row_h(M)
    Tp = v*(row_h(M)+(M-target)/(1-M*M))
    cost = v*(target-M)*(row_h(M)-hr*(1+SIGNS[l]))
    poly = den*((-weight)*(Poly(T0+cost)+(m-M)*Tp)-a[l]-(m-M)*b[l])
    field = den*(m-target)*(weight*v)
    radi = max(abs(x), abs(y))
    L = R(1)-radi*radi
    herror = (y-x)**2*radi/(4*L*L)
    post = [(m-h[l][1])*(1/(h[l][0]-h[l][1]))]
    post.append(1-post[0])
    for j in IND:
        q = h[l][j]
        g = U[l][j]
        d = line(d0[j], d1[j])
        # Uniform upper bound on the second derivative in m of g*c.
        b2 = abs(g)*2*(1+radi)/((1-q*q)*L*L)
        for z in IND:
            for m0, dd in [(x, d0[j]), (y, d1[j])]:
                coeff = compare(star(l, m0, j, z), q)
                assert (dd-g*coeff-b2*(y-x)**2/8).l > box(TOL).u, (l, x, y, j, z)
            R0 = rho(l, j, z)
            w, t = heat(*rates, j, z)
            rv = q0[j][z]
            f = (w*rv+t)*H(rv)
            deriv = w*H(rv)+(w*rv+t)/(1-rv*rv)
            factor = post[j]*post[z]*(1+q*h[l][z])
            D = 1-m*R0
            N = R0-m
            vel = D*g+d*(D*q-N)
            Hnum = N*w+D*t
            core = Hnum*(H(q)+H(h[l][z]))+D*f+(N-D*rv)*deriv
            core += vel*(2*kap*(2+SIGNS[j]+SIGNS[z]))
            core -= line(K0[j][z]*(1-R0*x), K1[j][z]*(1-R0*y))
            # Interpolation of the velocity in v instead of m.
            core -= Poly(0, 1, -1)*(4*abs(d1[j]-d0[j])*(y-x)*(1-q*R0))
            poly += factor*core
            field -= factor*Hnum
    bounds = field.bern()
    M0 = max(max(abs(i.l), abs(i.u)) for i in bounds)
    final = poly+field*line(row_h(x), row_h(y))-R(M0, S)*herror
    return min(q.l for q in final.bern())

# The nodes below are rounded to a common dyadic scale.
# Recursion on the interpolation coordinate uses exact integer midpoints
# with the denominator doubled at each step.
DEN = 1 << 40
GRID = 512
MAXV = R(23, 25)


@lru_cache(None)
def lattice(j):
    val = H(R(j, GRID))
    low = val.l*DEN//S
    assert val.u*DEN <= (low+2)*S
    return low


def gap(v, a, k0, den):
    # A lower bound on (k0/den - 2 a H(v/den)/den) times den*DEN.
    j = (GRID*v)//den
    x, y = GRID*v-j*den, GRID*den-j*v
    assert 0 <= 75*x <= y
    h0 = lattice(j)
    h0 += DEN*x//y + DEN*x**3//(3*y**3)+DEN*x**5//(5*y**5)
    # Two units for the lattice, three for flooring and one for the tail.
    if a >= 0:
        h0 += 6
    return k0*DEN-2*a*h0


def visit(x, y, den, depth):
    p, a, k0, g0 = x
    q, b, k1, g1 = y
    assert g0 > 0 and g1 > 0
    dv, da = q-p, b-a
    d0, d1 = den*den-p*p, den*den-q*q
    maxnum = max(-dv*(da*d0+dv*a*p), -dv*(da*d1+dv*b*q))
    if maxnum <= 0 or min(g0, g1)*2*min(d0, d1)**2 > DEN*den*maxnum:
        return 1, depth
    assert depth < 20
    z = (p+q, a+b, k0+k1, gap(p+q, a+b, k0+k1, 2*den))
    n, d = visit((2*p, 2*a, 2*k0, 2*g0), z, 2*den, depth+1)
    m, e = visit(z, (2*q, 2*b, 2*k1, 2*g1), 2*den, depth+1)
    return n+m, max(d, e)


def verify_pairs(points):
    assert 1/(GRID*(1-MAXV*(MAXV+R(1, GRID)))) < R(1, 75)
    assert DEN < 7*75**7*(1-R(1, 75**2))
    assert H(MAXV).u < box(2).l
    assert 1/(1-MAXV**2) < 7
    rows = []
    for x, a, k0 in points:
        assert abs(x) < MAXV-R(1, DEN) and abs(a) < 4-R(1, DEN)
        v = x*DEN//1
        w = a*DEN//1
        z = k0*DEN//1-100
        rows.append((v, w, z, gap(v, w, z, DEN)))
    n, d = 0, 0
    for j, x in enumerate(rows):
        for i in range(j+1):
            add, dep = visit(x, rows[i], DEN, 0)
            n += add
            d = max(d, dep)
    return n, d


def readfile(path):
    with open(path, encoding="utf-8") as f:
        n = int(next(f))
        def row():
            return [R(int(x), 10**9) for x in next(f).split()]
        data = row()
        assert len(data) == 12
        U = [data[:2], data[2:4]]
        rates, weight = data[4:7], data[7]
        a, b = data[8:10], data[10:12]
        assert min(rates+[weight]) > 0
        knots = {}
        for l in IND:
            for i in range(n+1):
                D, E, K00, K01, K10, K11 = row()
                knots[l, i] = [D, E], [[K00, K01], [K10, K11]]
        assert not f.read().strip()
    return n, (U, rates, weight, a, b), knots


def verify(path):
    n, params, knots = readfile(path)
    U, rates, weight, a, b = params
    print("Objective", box(sum(mass[l]*a[l] for l in IND)))
    assert sum(mass[l]*a[l] for l in IND) > 0
    velocities = []
    for y in IND:
        base = k*(1+SIGNS[y])
        mean = sum(marg[l][y]*U[l][y] for l in IND)/sum(marg[l][y] for l in IND)
        velocities.append(mean)
        for l in IND:
            q = h[l][y]
            diff = U[l][y]*(H(q)-H(base))-(q-base)*mean/(1-base*base)
            print("Derivative", l, y, diff)
            assert diff.u < 0
    x0 = sum(marg[l][y]*U[l][y] for l, y in product(IND, repeat=2))
    print("First correlation drift", box(x0))
    assert x0 < 0 and velocities[0] < 0 < velocities[1]
    points = {key: [] for key in product(IND, repeat=2)}
    low = S
    for l in IND:
        xi = [h[l][1]+(h[l][0]-h[l][1])*R(j, n) for j in range(n+1)]
        for i, x in enumerate(xi):
            d, K0 = knots[l, i]
            for y, z in product(IND, repeat=2):
                v = star(l, x, y, z)
                w, t = heat(*rates, y, z)
                g = U[l][y]-d[y]*(v-h[l][y])
                points[y, z].append((v, w*v+t+g, K0[y][z]))
            if i < n:
                d1, K1 = knots[l, i+1]
                bound = cell(l, x, xi[i+1], d, d1, K0, K1, params)
                assert bound > 0, (l, i, bound/S)
                low = min(low, bound)
    print("Number of intervals", 2*n)
    print("Lowest coefficient", box(R(low, S)))
    for y, z in product(IND, repeat=2):
        num, dep = verify_pairs(points[y, z])
        print("Pair test", y, z, "intervals", num, "depth", dep)


if __name__ == "__main__":
    verify(Path(__file__).with_suffix(".dat"))
