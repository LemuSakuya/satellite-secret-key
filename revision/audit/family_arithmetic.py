"""Independent interval arithmetic for the three-parameter inequality audit.

Source variables use scaled, fixed total-degree integer polynomials. Posterior
variables use Bernstein coefficients directly on [0,1]. There are no imports
from the original checker. All decisions take place over integers or fractions.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb
from os import environ

if not __debug__:
    raise RuntimeError("Enable assertions")

D = int(environ.get("FAMILY_AUDIT_DEGREE","5"))
assert D in (5,6,7)
S = 1 << 118
MULTI = tuple(sorted((v for v in product(range(D+1),repeat=3) if sum(v)<=D),
                     key=lambda v:(sum(v),v)))
J = {v:i for i,v in enumerate(MULTI)}
N = len(MULTI)
assert N == comb(D+3,3) and MULTI[0] == (0,0,0)
UNITS = tuple(next(i for i,t in enumerate(MULTI) if t[j]==1) for j in range(3))
PRODUCT = tuple(tuple((j,J[(a+x,b+y,c+z)]) for j,(x,y,z) in enumerate(MULTI)
                      if a+b+c+x+y+z<=D) for a,b,c in MULTI)
assert sum(map(len,PRODUCT)) == comb(D+6,6)
FOLD = tuple(tuple(tuple((J[t[:k]+(j,)+t[k+1:]],comb(t[k],j) << (D-t[k]),t[k]-j)
                         for j in range(t[k]+1)) for t in MULTI) for k in range(3))
CORNER = tuple(tuple((-1)**sum(v[k] for k in range(3) if bit[k]) for v in MULTI)
               for bit in product((0,1),repeat=3))


def ceil(a,b):
    return -(-a//b)


def upper(z):
    return ceil(z.numerator*S,z.denominator)


def coeff0(x):
    return (x,) + (0,)*(N-1)


def certify(a,r,depth=0):
    """Test p-r on the source cube. Restrict monotone axes or recenter."""
    if a[0]-r > sum(map(abs,a[1:])):
        return True
    if a[0]<=r or depth>=24:
        return False
    slope=[0,0,0]
    for v,idx in zip(a,MULTI):
        if v:
            for k,p in enumerate(idx):
                slope[k]+=p*abs(v)
    for k,j in enumerate(UNITS):
        if 2*abs(a[j])>=slope[k]>0:
            # The polynomial, excluding its absolute remainder, is monotone.
            sign = -1 if a[j]>0 else 1
            b=[0]*N
            for v,row in zip(a,FOLD[k]):
                if v:
                    i,_,power = row[0]
                    b[i]+=v*sign**power
            return certify(b,r,depth+1)
    if any(sum(x*y for x,y in zip(a,row))<=r for row in CORNER):
        return False
    k = max(range(3),key=slope.__getitem__)
    # Substitute x_k=(u+sign)/2 and multiply the whole test by 2^D.
    for sign in (-1,1):
        b=[0]*N
        for v,row in zip(a,FOLD[k]):
            if v:
                for i,mult,power in row:
                    b[i]+=v*mult*sign**power
        if not certify(b,r<<D,depth+1):
            return False
    return True


@lru_cache(None)
def center_atanh(n):
    """Bound atanh(n/S) directly with the positive odd series and an upper tail."""
    if n<0:
        a,r=center_atanh(-n)
        return -a,r
    assert 0<=n<S
    if not n:
        return 0,0
    sq=n*n
    lo=hi=n
    low=high=0
    k=1
    while True:
        low+=lo//k
        high+=ceil(hi,k)
        lo=lo*sq//(S*S)
        hi=ceil(hi*sq,S*S)
        k+=2
        tail=ceil(hi*S*S,k*(S*S-sq))
        if tail<=2:
            return low,high-low+tail
        assert k<10000


class Model:
    __slots__=("a","r","norm")

    def __init__(self, values, radius):
        assert radius>=0
        self.a=tuple(values)
        assert len(self.a)==N
        self.r=radius
        self.norm=sum(map(abs,self.a))

    @classmethod
    def scalar(cls, x):
        if isinstance(x,Model):
            return x
        if isinstance(x,str):
            x=F(x)
        assert isinstance(x,(F,int))
        v,rem=divmod(x.numerator*S,x.denominator)
        return cls(coeff0(v),int(bool(rem)))

    @classmethod
    def variable(cls,k):
        a=[0]*N
        a[UNITS[k]]=S
        return cls(a,0)

    def size(self):
        return F(self.norm+self.r,S)

    def lower(self):
        return F(self.a[0]-(self.norm-abs(self.a[0])+self.r),S)

    def upper(self):
        return -(-self).lower()

    def positive(self):
        return certify(self.a,self.r)

    def inflate(self, eps):
        assert eps>=0
        return Model(self.a,self.r+upper(eps))

    def __neg__(self):
        return Model((-u for u in self.a),self.r)

    def __add__(self,other):
        if isinstance(other,Curve):
            return NotImplemented
        b=Model.scalar(other)
        return Model((u+v for u,v in zip(self.a,b.a)),self.r+b.r)
    __radd__=__add__

    def __sub__(self,other):
        return self+(-other)

    def __rsub__(self,other):
        return (-self)+other

    def __mul__(self,other):
        if isinstance(other,Curve):
            return NotImplemented
        if isinstance(other,int):
            if other==1:
                return self
            return Model((v*other for v in self.a),self.r*abs(other))
        if isinstance(other,F):
            p,q=other.numerator,other.denominator
            if q==1:
                return self*p
            return Model((v*p//q for v in self.a),ceil(abs(p)*self.r,q)+N)
        b=other
        assert isinstance(b,Model)
        # Start with the full L1 product including the radii. Subtract the
        # magnitudes of precisely the monomial products that are retained.
        r=(self.norm+self.r)*(b.norm+b.r)
        dst=[0]*N
        for u,row in zip(self.a,PRODUCT):
            if u:
                for j,k in row:
                    t=u*b.a[j]
                    dst[k]+=t
                    r-=abs(t)
        return Model((v//S for v in dst),ceil(r,S)+N)

    __rmul__=__mul__

    def __pow__(self,n):
        assert isinstance(n,int) and n>=0
        if not n:
            return Model.scalar(1)
        if n==1:
            return self
        a=self**(n//2)
        return (a*a)*self if n%2 else a*a

    def __truediv__(self,b):
        if isinstance(b,Model):
            return self*b.inv()
        return self*(F(1)/b)

    def __rtruediv__(self,b):
        return self.inv()*b

    def inv(self):
        c=F(self.a[0],S)
        assert c
        z=(c-self)/c
        v=z.size()
        assert v<1
        f=Model.scalar(1)
        for _ in range(D):
            f=f*z+1
        return f.inflate(v**(D+1)/(1-v))/c

    def h(self):
        c=F(self.a[0],S)
        u=self-c
        z=u.size()/(1-abs(c))
        assert 0<=z<1
        value,r=center_atanh(self.a[0])
        out=Model(coeff0(value),r)
        # Differentiate H at c and integrate the two geometric series.
        left,right=u/(1-c),u/(-1-c)
        a,b=left,right
        for i in range(1,D+1):
            out+=(a-b)/(2*i)
            if i<D:
                a,b=a*left,b*right
        return out.inflate(z**(D+1)/((D+1)*(1-z)))


def combination(terms,den):
    """One directed division after a signed integer linear combination."""
    a=[0]*N
    r=0
    for n,b in terms:
        if n:
            r+=abs(n)*b.r
            for i,x in enumerate(b.a):
                a[i]+=n*x
    return Model((v//den for v in a),ceil(r,den)+N)


def halve(a,b):
    return Model(((u+v)//2 for u,v in zip(a.a,b.a)),ceil(a.r+b.r,2)+N)


def divide_polygon(row,t=F(1,2)):
    assert 0<=t<=1
    left=[row[0]]
    right=[row[-1]]
    a,b=t.numerator,t.denominator
    while len(row)>1:
        if t==F(1,2):
            row=tuple(halve(x,y) for x,y in zip(row,row[1:]))
        else:
            row=tuple(combination(((b-a,x),(a,y)),b) for x,y in zip(row,row[1:]))
        left.append(row[0])
        right.append(row[-1])
    return tuple(left),tuple(reversed(right))


@lru_cache(None)
def elev_weights(n,d):
    return tuple((comb(d,j),tuple((comb(n,i)*comb(d-n,j-i),i)
                     for i in range(max(0,j+n-d),min(n,j)+1))) for j in range(d+1))


class Curve:
    """Univariate Bernstein polynomial on [0,1] with source-model coefficients."""
    __slots__=("c","n")

    def __init__(self,coef):
        self.c=tuple(Model.scalar(x) for x in coef)
        self.n=len(self.c)-1
        assert self.n>=0

    def restrict(self,a,b):
        assert 0<=a<b<=1
        row=self.c
        if b<1:
            row=divide_polygon(row,b)[0]
        if a>0:
            row=divide_polygon(row,a/b)[1]
        return Curve(row)

    def elevate(self,d):
        assert d>=self.n
        if d==self.n:
            return self.c
        if self.n==0:
            return self.c*(d+1)
        return tuple(combination(((m,self.c[i]) for m,i in row),den)
                     for den,row in elev_weights(self.n,d))

    def __neg__(self):
        return Curve(-a for a in self.c)

    def __add__(self,b):
        if not isinstance(b,Curve):
            return Curve(a+b for a in self.c)
        d=max(self.n,b.n)
        return Curve(x+y for x,y in zip(self.elevate(d),b.elevate(d)))

    __radd__=__add__
    def __sub__(self,x):
        return self+(-x)
    def __rsub__(self,x):
        return -self+x

    def __mul__(self,b):
        if not isinstance(b,Curve):
            return Curve(a*b for a in self.c)
        n,m=self.n,b.n
        parts=[[] for _ in range(n+m+1)]
        for i,x in enumerate(self.c):
            for j,y in enumerate(b.c):
                parts[i+j].append((comb(n,i)*comb(m,j),x*y))
        return Curve(combination(piece,comb(n+m,k)) for k,piece in enumerate(parts))

    __rmul__=__mul__

    def h(self):
        assert self.n==1
        v,w=self.c
        c,a=(w+v)/2,(w-v)/2
        assert c.size()<1
        z=a.size()/(1-c.size())
        assert z<F(3,10)
        n=1
        while z**(n+1)/((n+1)*(1-z))>F(1,1<<40):
            n+=1
        us,vs=a/(1-c),a/(-1-c)
        x,y=us,vs
        power=[c.h().inflate(z**(n+1)/((n+1)*(1-z)))]
        for i in range(1,n+1):
            power.append((x-y)/(2*i))
            x,y=x*us,y*vs
        # Horner in Bernstein coordinates. Each step multiplies by 2t-1.
        row=[power.pop()]
        while power:
            d=len(row)
            p=power.pop()
            row=[p-row[0]] + [p+combination(((j,row[j-1]),(j-d,row[j])),d)
                               for j in range(1,d)] + [p+row[-1]]
        return Curve(row)


def positive_rows(matrix,depth=0):
    if all(x.positive() for row in matrix for x in row):
        return 1,depth
    if depth>=24:
        raise ArithmeticError("Bernstein test unresolved")
    n,m=len(matrix),len(matrix[0])
    assert n>1 or m>1
    transpose=n>1 and (m==1 or depth%2==0)
    if transpose:
        matrix=tuple(zip(*matrix))
    left,right=zip(*(divide_polygon(row) for row in matrix))
    if transpose:
        left,right=tuple(zip(*left)),tuple(zip(*right))
    a,b=positive_rows(left,depth+1)
    c,d=positive_rows(right,depth+1)
    return a+c,max(b,d)


def positive_sum(terms):
    """Check an explicit sum of products f(x)g(b) by Bernstein subdivision."""
    X=max(a.n for a,b in terms)
    Y=max(b.n for a,b in terms)
    terms=[(a.elevate(X),b.elevate(Y)) for a,b in terms]
    matrix=tuple(tuple(sum(a[i]*b[j] for a,b in terms) for j in range(Y+1))
                 for i in range(X+1))
    return positive_rows(matrix)
