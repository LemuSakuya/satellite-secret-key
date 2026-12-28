"""Verify the four-vertex inequalities of score-quad.md on continuous domains.

All operations use the standard library. The proof uses exact fractions,
integer lower bounds on Bernstein coefficients, and analytic error bounds
for the inverse hyperbolic tangent. It does not call an LP solver.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb

if not __debug__:
    raise RuntimeError("Enable assertions for the certificate")


UNIT = 10**8
U_RAW = [[-11578570, -24822068], [28648425, 15784316]]
W_RAW = 148776041
S_RAW = [14855531, 28489714, 56654755]
A_RAW = [-17283319, 26890279]
B_RAW = [74499592, 99418860]
J_RAW = {
    (0, 0): [49479707, 26124805, 139142310, 66464324, 319464726],
    (0, 1): [-5687909, 20353398, 89077785, 101880502, 225526691],
    (1, 0): [-24790457, 11006283, 51860209, 78541260, 183110564],
    (1, 1): [-110084036, 9294763, -12484263, 52921286, 72441830],
}
D_RAW = {
    (0, 0): [-20763495, -15873756],
    (0, 1): [18032560, -7266119],
    (1, 0): [13750397, 8318309],
    (1, 1): [-1493543, -4486526],
}
K_RAW = {
    (0, 0, 0): [-11217595, -9711490, -8336085, -9822156, -9021212, -13397739],
    (0, 0, 1): [-43462001, -31917415, -26317714, -25321691, -23962921, -27761018],
    (0, 1, 0): [-26345375, -27606956, -26348165, -27498154, -23425094, -30907394],
    (0, 1, 1): [-52051623, -49751358, -45931249, -44663799, -41375815, -44080342],
    (1, 0, 0): [13479261, 27070681, 29130152, 37512813, 41252495, 45966817],
    (1, 0, 1): [11437824, 26882529, 37803991, 47792130, 53906372, 60129629],
    (1, 1, 0): [-2704060, 14075860, 16931911, 27507974, 27351025, 27246303],
    (1, 1, 1): [-7174710, 3266735, 11946461, 15430643, 20224838, 21372732],
}

VALUES = (0, 1)
E = [1, -1]
R = F(21, 50)
C = F(9, 25)
ALPHA = F(21, 34)
END_OVERLAP = R*R + (C-R*R)**2/(1-R*R)
P = (1+END_OVERLAP)/2
PROB = [P, 1-P]
MU = [R/P, F(0)]
BRIDGE_WEIGHT = [F(1), F(".76566")]
RHO = [F(".65443")]
RHO.append(P*(MU[0]-RHO[0])/((1-P)*BRIDGE_WEIGHT[1]))
BOUNDS = {
    (0, 0): (F(".26"), F(".92")),
    (0, 1): (F("-.27"), F(".77")),
    (1, 0): (F("-.27"), F(".77")),
    (1, 1): (F("-.68"), F(".43")),
}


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
U = {(l,y): F(U_RAW[l][y], UNIT) for l,y in product(VALUES,repeat=2)}
# Enforce the zero pooled velocity exactly.
U[1,1] -= sum(XZ[a]*U[a] for a in XZ)/XZ[1,1]
W = F(W_RAW, UNIT)
S, A, B = [[F(t, UNIT) for t in row] for row in [S_RAW,A_RAW,B_RAW]]


def q0(y,z):
    total = num = F(0)
    for l in VALUES:
        for e in VALUES:
            a,b = y^e,z^e
            p = PROB[l]*mass(l,a,b,MU[l])
            total += p
            num += p*E[e]*v(l,a,b,MU[l])
    return num/total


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
ERR = F(1,10**6)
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
    if min(dl,dr)>value+ERR:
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
        for l in VALUES:
            q = Q[l,y]
            gain = velocity[l,y]*(ah(q)-ah(m0))-mean*(q-m0)/(1-m0*m0)
            assert gain < -ERR


def certify_parameters():
    """Both successive one-terminal comparisons use the same row test."""
    assert sum(PROB)==1 and min(PROB)>0
    assert all(Q[l,1]<MU[l]<Q[l,0] for l in VALUES)
    assert sum(XZ.values())==1 and min(XZ.values())>0
    assert sum(XZ[l,0] for l in VALUES)==(1+C)/2==R/ALPHA
    assert all(0<x<1 for x in RHO)
    assert all(0<w<=1 for w in BRIDGE_WEIGHT)
    assert all(abs(d)<UNIT for row in D_RAW.values() for d in row)
    assert 0 < W < 2 and sum(S)==1 and min(S)>=0
    assert all(q0(y,z)==-q0(1-y,1-z) for y,z in XZ)
    assert all(-F(".92")<=a<b<=F(".92") for a,b in BOUNDS.values())
    bridge = {(l,y): BRIDGE_WEIGHT[l]*(RHO[l]-Q[l,y]) for l,y in XZ}
    certify_pair(bridge)
    certify_pair(U)
    print("Both two-stage contractions verified")
    gain = sum(PROB[l]*A[l] for l in VALUES)
    assert gain > F(3,100000)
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
    assert bl<=vmin<=vmax<=bh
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
                print("Pointwise",l,y,z,certify_point(l,y,z,*BOUNDS[y,z]))


    print("All four-vertex inequalities verified")


if __name__=="__main__":
    main()
