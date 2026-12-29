"""Check the central satellite-source continuous witness for the physical comparison.

Supply no optimizer or floating-point input. All decimal strings are rational.
The proof uses polynomial enclosures and downward Bernstein subdivision.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb

if not __debug__:
    raise RuntimeError("Enable assertions for the certificate")


VALUES = (0, 1)
E = [1, -1]
R = F(21, 50)
C = F(9, 25)
ALPHA = F(21, 34)
END_OVERLAP = R*R + (C-R*R)**2/(1-R*R)
P = (1+END_OVERLAP)/2
PROB = [P, 1-P]
MU = [R/P, F(0)]
BOUNDS = {(0,0): (F(".24"), F(".94")), (1,1): (F("-.715"), F(".455")),
          (0,1): (F("-.30"), F(".80")), (1,0): (F("-.30"), F(".80"))}

def field_sum(x, y):
    return (x+y)/(1+x*y)


Q = {(l,y): field_sum(ALPHA*(1-l), E[y]*field_sum(ALPHA,-R))
     for l,y in product(VALUES, repeat=2)}


def v(l, y, z, m):
    return field_sum(field_sum(Q[l,y], Q[l,z]), -m)


def mass(l, y, z, m):
    x = (m-Q[l,1])/(Q[l,0]-Q[l,1])
    prob = [x, 1-x]
    return prob[y]*prob[z]*(1+(Q[l,y]-m)*(Q[l,z]-m)/(1-m*m))


XZ = {(l,y): PROB[l]*sum(mass(l,y,z,MU[l]) for z in VALUES)
      for l,y in product(VALUES,repeat=2)}
from pathlib import Path
import sys

INPUT = Path(__file__).with_name("sharp.dat")
if __name__=="__main__" and len(sys.argv)>1:
    INPUT = Path(sys.argv[1])
UNIT, *raw = map(int, INPUT.read_text().split())
assert UNIT>0 and len(raw)==89
values = [F(k,UNIT) for k in raw]
S = values[:3]
GAMMA = values[5]
U = {(0,y): values[3+y] for y in VALUES}
for y in VALUES:
    base = ALPHA*(1-y)
    mass0 = XZ[0,y]+XZ[1,y]
    U[1,y] = (GAMMA*(R-base)*mass0 - XZ[0,y]*U[0,y])/XZ[1,y]
BRIDGE_WEIGHT = values[6:8]
RHO = [values[8]/BRIDGE_WEIGHT[0], (R*BRIDGE_WEIGHT[0]-P*values[8])/((1-P)*BRIDGE_WEIGHT[1])]
A, B = values[9:11],values[11:13]
W = F(1)  # The bridge weights already include the multiplier.


def blocks(index, size, dim):
    return {a:raw[index+size*j:index+size*(j+1)] for j,a in enumerate(product(VALUES,repeat=dim))}


D_RAW = blocks(13,2,2)
J_RAW = blocks(21,5,2)
K_RAW = blocks(41,6,3)


def q0(y,z):
    return F(".66936")*E[y] if y==z else F(0)


# Natural inverse hyperbolic tangent. The output differs from the
# exact value by less than 10^(-28). No floating-point logarithms.
@lru_cache(None)
def ah(x):
    x = F(x)
    assert abs(x) <= F(".95")
    if x < 0:
        return -ah(-x)
    def half_log(y):
        assert 1 <= y <= 2
        w = (y-1)/(y+1)
        s = sum(w**(2*j+1)/(2*j+1) for j in range(35))
        assert F(1,3)**71*F(9,8)/71 < F(1,10**34)
        return F((s*10**31)//1,10**31)
    y = (1+x)/(1-x)
    k = 0
    while y > 2:
        k += 1
        y /= 2
    assert k <= 6
    return k*half_log(F(2))+half_log(y)


class Poly:
    """Rational monomial coefficients in increasing degree."""
    def __init__(self, x):
        if isinstance(x, Poly):
            self.c = x.c
        elif isinstance(x, (tuple,list)):
            self.c = tuple(x)
        else:
            self.c = (F(x),)
        assert all(isinstance(v,F) for v in self.c)

    def __add__(self, other):
        a,b = self.c, Poly(other).c
        m = max(len(a),len(b))
        a += (0,)*(m-len(a))
        b += (0,)*(m-len(b))
        return Poly([x+y for x,y in zip(a,b)])
    __radd__ = __add__
    def __neg__(self):
        return Poly([-x for x in self.c])
    def __sub__(self,other):
        return self + (-Poly(other))
    def __rsub__(self,other):
        return -self + other
    def __mul__(self, other):
        a,b = self.c, Poly(other).c
        c = [F(0)]*(len(a)+len(b)-1)
        for i,x in enumerate(a):
            for j,y in enumerate(b):
                c[i+j] += x*y
        return Poly(c)
    __rmul__ = __mul__
    def __truediv__(self, other):
        return self*(1/F(other))
    def __pow__(self, n):
        assert n >= 0
        return self*(self**(n-1)) if n else Poly(1)
    def bernstein(self, degree):
        assert degree+1 >= len(self.c)
        w = [v/comb(degree,j) for j,v in enumerate(self.c)]
        out = [sum(v*comb(i,j) for j,v in enumerate(w) if j <= i)
               for i in range(degree+1)]
        assert all(isinstance(x,F) for x in out)
        return out


X = Poly([F(0),F(1)])
ERR = F(1,10**7)
SCALE = 10**18


def bp(raw, x=X):
    n = len(raw)-1
    return sum(F(s*comb(n,j),UNIT)*x**j*(1-x)**(n-j)
               for j,s in enumerate(raw))


def ht(a,b):
    """Polynomial for atanh(a+(b-a)x), x in [0,1]."""
    c = (a+b)/2
    z = (b-a)/(2*(1-abs(c)))
    assert 0 < z <= F(".43")
    assert z**25/(25*(1-z))+F(1,10**28) < F(1,10**9)
    delta = (b-a)*(X-F(1,2))
    v = Poly(ah(c))
    power = Poly(1)
    for j in range(1,25):
        power *= delta
        v += power*((1/(1-c))**j - (-1/(1+c))**j)/(2*j)
    return v


def split(v):
    """De Casteljau halving with downward rounding."""
    left,right = [v[0]], [v[-1]]
    while len(v)>1:
        v=[(a+b)//2 for a,b in zip(v,v[1:])]
        left.append(v[0])
        right.append(v[-1])
    return left,right[::-1]


def prove(v,level=0):
    """Positive Bernstein coefficients certify the entire current box."""
    if min(map(min,v))>0:
        return 1,level
    assert level<50
    if level%2==0 and len(v)>1:
        vv = list(zip(*v))
        left,right = zip(*(split(row) for row in vv))
        left,right = list(zip(*left)),list(zip(*right))
    else:
        left,right = zip(*(split(row) for row in v))
    a,h = prove(left,level+1)
    b,j = prove(right,level+1)
    return a+b,max(h,j)


def outer_certificate(terms):
    """Bound a bivariate polynomial given as a sum of separable terms."""
    terms = [(Poly(x),Poly(y)) for x,y in terms]
    dx = max(len(x.c) for x,y in terms)-1
    dy = max(len(y.c) for x,y in terms)-1
    matrix = [[0]*(dy+1) for _ in range(dx+1)]
    for x,y in terms:
        bx = x.bernstein(dx)
        by = y.bernstein(dy)
        for i,vx in enumerate(bx):
            for j,vy in enumerate(by):
                matrix[i][j] += (SCALE*vx*vy)//1
    return prove(matrix)


def coefficient(x,y,upper):
    """Upper or lower bound for the coefficient in the row contraction."""
    if x==y:
        return y/(1-y*y)
    h = ah(x)-ah(y)
    assert abs(h)>F(1,10**24)
    h += (1 if upper else -1)*F(1,10**26)
    return 1/(x-y)-1/(h*(1-y*y))


def certify_d(l,y,left=F(0),right=F(1),depth=0):
    """Use the monotone coefficient and linear d on dyadic intervals."""
    assert depth<40
    # Both possible final rows, including mixtures, are covered.
    a,b = D_RAW[l,y]
    dl,dr = [(a+(b-a)*x)/UNIT for x in [left,right]]
    x = left if U[l,y] >= 0 else right
    m = Q[l,1]+(Q[l,0]-Q[l,1])*x
    z = 0 if U[l,y] >= 0 else 1
    u = U[l,y]
    value = u*coefficient(v(l,y,z,m),Q[l,y],u>=0)
    if min(dl,dr)>value+F(".00595"):
        return 1,depth
    middle = (left+right)/2
    a,h = certify_d(l,y,left,middle,depth+1)
    b,k = certify_d(l,y,middle,right,depth+1)
    return a+b,max(h,k)

ETA = ah(R)
KAPPA = ah(ALPHA)/2


def certify_pair(velocity):
    """Check averaged velocities and all endpoint derivatives."""
    assert sum(XZ[a]*velocity[a] for a in XZ) == 0
    assert max(abs(t) for t in velocity.values()) < 1
    for y in VALUES:
        mean = sum(XZ[l,y]*velocity[l,y] for l in VALUES)/sum(XZ[l,y] for l in VALUES)
        m0 = ALPHA*(1-y)
        assert Q[1,y] < m0 < Q[0,y]
        assert sum(XZ[l,y]*(Q[l,y]-m0) for l in VALUES)==0
        assert E[y]*mean < -ERR
        if velocity==U:
            assert mean==GAMMA*(R-m0)
        for l in VALUES:
            q = Q[l,y]
            gain = velocity[l,y]*(ah(q)-ah(m0))-mean*(q-m0)/(1-m0*m0)
            assert gain < (-F(".03") if velocity==U else -F("0.00000095"))


def certify_parameters():
    """Both successive one-terminal comparisons use the same row test."""
    assert sum(PROB)==1 and min(PROB)>0
    assert all(Q[l,1]<MU[l]<Q[l,0] for l in VALUES)
    assert sum(XZ.values())==1 and min(XZ.values())>0
    assert sum(XZ[l,0] for l in VALUES)==(1+C)/2==R/ALPHA
    assert all(0<x<1 for x in RHO)
    assert all(1<w<F("1.5") for w in BRIDGE_WEIGHT)
    assert GAMMA==F(".001")
    assert all(abs(u)<F(".30") for u in U.values())
    assert all(abs(t)<F(".21") for t in values[13:21])
    assert max(abs(t) for t in values[21:41])<4
    assert max(abs(t) for t in values[41:])<1
    assert all(abs(t)<1 for t in A+B)
    assert all(abs(q)<F(".76") for q in Q.values())
    for l in VALUES:
        w,rho = BRIDGE_WEIGHT[l], RHO[l]
        assert (F("2.25")-w)**2 < w*w*(1-rho*rho)
    print("Uniform row slack above 0.00595 and bridge curvature above 2.25")
    assert all(abs(d)<UNIT for row in D_RAW.values() for d in row)
    assert 0 < W < 2 and sum(S)==1 and min(S)>=0
    assert all(q0(y,z)==-q0(1-y,1-z) for y,z in XZ)
    assert all(-F(".92")<=a<b<=F(".94") for a,b in BOUNDS.values())
    bridge = {(l,y): BRIDGE_WEIGHT[l]*(RHO[l]-Q[l,y]) for l,y in XZ}
    assert max(abs(s) for s in bridge.values()) < F(".4")
    assert min(Q[0,y]-Q[1,y] for y in VALUES)>F(".4")
    cost = P*BRIDGE_WEIGHT[0]*(MU[0]-RHO[0])*(2*ETA-ah(MU[0]))
    assert cost+F(1,10**24)<F(".001514324")
    assert (F(".001514324")+F(1,10**10)+F(1,10**37))/F("2.25") < F(".000673034")
    print("Bridge cost below 0.001514324 and sign divergence below 0.000673034")
    certify_pair(bridge)
    certify_pair(U)
    print("Both two-stage contractions verified")
    gain = sum(PROB[l]*A[l] for l in VALUES)
    assert gain > F(5,100000)
    print("Exact weighted intercept",gain)


def certify_aggregate(l):
    """Multiply the average inequality by 1-m^2 and reserve ERR."""
    lo,hi = Q[l,1],Q[l,0]
    m = lo+(hi-lo)*X
    hm = ht(lo,hi)
    w, rho = BRIDGE_WEIGHT[l], RHO[l]
    x = MU[l]
    penalty = w*((m-rho)*hm -(x-rho)*ah(x)
                 -(ah(x)+(x-rho)/(1-x*x))*(m-x)
                 -(rho-x)*(ah(x)-ETA*(1+E[l])))
    total = (1-m*m)*(W*penalty-A[l]-B[l]*(m-x)) - ERR
    for y,z in product(VALUES,repeat=2):
        pi=[X,1-X]
        total += (bp(K_RAW[l,y,z])*pi[y]*pi[z]
                  *(1-m*m+(Q[l,y]-m)*(Q[l,z]-m)))
    out = total.bernstein(len(total.c)-1)
    return prove([[(SCALE*c)//1 for c in out]])


def certify_point(l,y,z,lo,hi):
    """Multiply the pointwise inequality by 1-base*m and reserve ERR."""
    if (hi-lo)/(2-abs(lo+hi))>F(".43"):
        mid=(lo+hi)/2
        a,h=certify_point(l,y,z,lo,mid)
        b,k=certify_point(l,y,z,mid,hi)
        return a+b,max(h,k)
    ml,mh=Q[l,1],Q[l,0]
    m=ml+(mh-ml)*X
    base=field_sum(Q[l,y],Q[l,z])
    numer=base-m
    denom=1-base*m
    assert max(abs(ml),abs(mh))<F(".8") and abs(base)<1
    hv=ah(Q[l,y])+ah(Q[l,z])-ht(ml,mh)
    b=lo+(hi-lo)*X
    hb=ht(lo,hi)
    vmin,vmax=v(l,y,z,mh),v(l,y,z,ml)
    bl,bh = BOUNDS[y,z]
    assert bl<=vmin<=vmax<=bh and max(abs(vmin), abs(vmax))<F(".92")
    j=bp(J_RAW[y,z],(b-bl)/(bh-bl))
    d=bp(D_RAW[l,y])
    k=bp(K_RAW[l,y,z])
    velocity=U[l,y]*denom-d*(numer-Q[l,y]*denom)
    target=KAPPA*(2+E[y]+E[z])
    h0=q0(y,z)
    assert abs(h0)<F(".8")
    weight,tau=(S[0]+S[1],(S[0]-S[1])*E[y]) if y==z else (S[2],F(0))
    const=(weight*numer+tau*denom)*hv
    const+=(weight*h0+tau)*ah(h0)*denom
    const+=(numer-h0*denom)*(weight*ah(h0)+(weight*h0+tau)/(1-h0*h0))
    const+=2*velocity*target-k*denom-ERR
    return outer_certificate([(const,1),(-2*denom,(weight*b+tau)*hb),
                              (-2*velocity,hb),(-numer,j),(denom,j*b)])


def main():
    certify_parameters()
    print("For each certificate report (leaf count, maximum subdivision depth)")
    for l in VALUES:
        print("Aggregate",l,certify_aggregate(l))
        for y in VALUES:
            print("Row contraction",l,y,certify_d(l,y))
            for z in VALUES:
                lo,hi=BOUNDS[y,z]
                if y==z==0:
                    hi=F(".92")
                print("Pointwise",l,y,z,certify_point(l,y,z,lo,hi))


    print("All four-vertex inequalities verified")


if __name__=="__main__":
    main()
