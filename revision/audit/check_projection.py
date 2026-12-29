"""Independent endpoint and projection audit for the central four-word test.

Run python3 -B check_projection.py [source-root]. The optional root has
root/sharp.dat and mixture/{projection,refine_projection}.py. Original
modules are used only to obtain the claimed coefficients to compare against.
"""
from contextlib import redirect_stdout
from io import StringIO
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from pathlib import Path
import sys
sys.dont_write_bytecode=True
from check_sharp import physical,R,P,ALPHA
from family_arithmetic import Model, Curve
from check_family_independent import PAIR,TRIPLE,WINDOW,SIGNS

if not __debug__:
    raise RuntimeError("Enable assertions")
ROOT=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent.parent
EPS=F("1e-10")
G1=F(".00594")
UNIT,*RAW=map(int,(ROOT/"root/sharp.dat").read_text().split())
VALUES=tuple(F(x,UNIT) for x in RAW)
W=VALUES[6:8]
S=VALUES[:3]
GAMMA=VALUES[5]
assert GAMMA==F(".001") and len(VALUES)==89 and UNIT==10**11
with redirect_stdout(StringIO()):
    Q,MASS,PROB,MU=physical()
U={}
for y,index in zip(SIGNS,(3,4)):
    U[1,y]=VALUES[index]
    U[-1,y]=(P[y]*GAMMA*(R-ALPHA[y])-MASS[1,y]*U[1,y])/MASS[-1,y]
D={key:VALUES[13+2*i:15+2*i] for i,key in enumerate(PAIR)}
J={key:VALUES[21+5*i:26+5*i] for i,key in enumerate(PAIR)}


@lru_cache(None)
def field(x):
    return Model.scalar(x).h()


def hull(data):
    a=tuple(data)
    return min(a),max(a)


def absh(rg):
    return max(map(abs,rg))


def enlarge(rg,w=EPS):
    return rg[0]-w,rg[1]+w


def v(l,y,z,b):
    a,c=Q[l,y],Q[l,z]
    return (a+c-b*(1+a*c))/(1+a*c-b*(a+c))


def qrow(l):
    return Q[l,-1],Q[l,1]


def nested():
    for l in SIGNS:
        lo,hi=qrow(l)
        kl=F()
        tv=F()
        for x in (lo,hi):
            tv=max(tv,sum(2*((1+s*hi)*(1+s*lo))**2*(1-s*x)/
                           ((hi-lo)**2*(1+s*x)**2) for s in SIGNS))
            for y,z in PAIR:
                ratio=(1-v(l,y,z,x)**2)/(1-x*x)
                kl=max(kl,ratio)
        assert kl<F("2.34")<F("1.53")**2 and tv<33
        print("Nested constants",l,"KL",kl,"TV",tv)
    w=W[0]
    target=VALUES[8]/w
    assert MU[1]>target
    loss=PROB[1]*w*(MU[1]-target)*(2*field(R)-field(MU[1]))
    assert loss.upper()<F(".001514324")
    assert (loss.upper()+EPS+F("1e-37"))/F("2.25")<F(".000673034")
    assert max(abs(W[0]*(target-Q[1,y])) for y in SIGNS)<F(".4")
    target1=(R*w-PROB[1]*VALUES[8])/(PROB[-1]*W[1])
    assert max(abs(W[1]*(target1-Q[-1,y])) for y in SIGNS)<F(".4")
    assert min(Q[1,y]-Q[-1,y] for y in SIGNS)>F(".4")
    assert 3*F(".4")**2/F(".36")+2*F(".8")**2/F(".36")**2<50
    assert 1/F(".36")*F(".4")**2/2 < 1
    assert (2*F("1e-100")+32*F("1e-50"))/EPS+1000*F("1e-100")<F("1e-37")
    assert 7*(F("1e-31")+F(1,3)**71*F(9,8)/71)<F("1e-30")
    assert 2*F("1e-30")/F("1e-4")<F("1e-24")
    print("Bridge cost, recovery transfer and logarithm rounding pass.")


def upper(x,k=10**8):
    return -((-x*k)//1)/F(k)


@lru_cache(None)
def hmax(rg,q):
    def secant(a,b):
        if a==b:
            return 1/(1-a*a)
        return ((field(a)-field(b))/(a-b)).upper()
    return upper(max(secant(a,b) for a,b in product(rg,(q-EPS,q+EPS))))


def hmin(rg,q):
    n=max(rg[0],min(rg[1],-q/2))
    return max(F(1),1/(1-(n*n+n*q+q*q)/3+2*EPS))


def grid(lo,hi,n,j):
    return lo+F(j,n)*(hi-lo)


R1={(l,y):enlarge(hull(v(l,y,z,m) for z,m in product(SIGNS,qrow(l)))) for l,y in PAIR}
R2={y:hull(t for l in SIGNS for t in R1[l,y]) for y in SIGNS}
R3=hull(t for y in SIGNS for t in R2[y])
assert absh(R3)<F(".92")


def controls_quadratic(fn):
    a,b=fn(F()),fn(F(1))
    return (a,2*fn(F(1,2))-(a+b)/2,b)


def ratio_range(p,q):
    assert min(q)>0
    return hull(a/b for a,b in zip(p,q,strict=True))


@lru_cache(None)
def cell(l,y,z,lo,hi):
    aa,bb=Q[l,y],Q[l,z]
    sign=-l
    def num(t):
        m=lo+t*(hi-lo)
        return aa+bb-m*(1+aa*bb)
    def den(t):
        m=lo+t*(hi-lo)
        return 1+aa*bb-m*(aa+bb)
    def slope(t):
        low,high=qrow(l)
        x=(lo+t*(hi-lo)-low)/(high-low)
        left,right=D[l,y]
        return left+x*(right-left)
    def velocity(t):
        return U[l,y]*den(t)-slope(t)*(num(t)-aa*den(t))
    # E, |E|/(1−sign v), and d−rho are ratios of quadratic control polygons
    # with positive denominator coefficients. This keeps numerator correlations.
    e=controls_quadratic(velocity)
    ee=ratio_range(e,controls_quadratic(den))
    assert sign*ee[0]>0 and sign*ee[1]>0 and absh(ee)<F(".34")
    denominator=controls_quadratic(lambda t:den(t)-sign*num(t))
    rho=ratio_range(tuple(sign*x for x in e),denominator)
    assert 0<rho[0]<=rho[1]<F(".72")
    assert rho[1]*max(abs(sign-v(l,y,z,b)) for b in qrow(l))<1
    diff=controls_quadratic(lambda t:((1-sign*aa)*slope(t)-sign*U[l,y])*den(t))
    return ratio_range(diff,denominator)


@lru_cache(None)
def drange(l,y,z,n,j):
    lo,hi=qrow(l)
    left,right=D[l,y]
    limit=enlarge(hull(grid(left,right,n,i) for i in (j,j+1)))
    assert absh(limit)<F(".21")
    pts=tuple(grid(lo,hi,12*n,k) for k in range(12*j,12*j+13))
    rg=hull(t for a,b in zip(pts,pts[1:]) for t in cell(l,y,z,a,b))
    return limit,enlarge(rg,2*EPS)


@lru_cache(None)
def second(y,lam2,refined):
    k3=hmax(R3,R)/(4*GAMMA)
    a=ALPHA[y]
    u=GAMMA*(R-a)
    d=(U[-1,y]-U[1,y])/(Q[1,y]-Q[-1,y])
    assert 0<d<F(".82")
    g2=d-abs(u)*(1+abs(a)+EPS)/(1-(abs(a)+EPS)**2)
    assert g2>F(".58")
    lower=hmin(R2[y],a) if refined else F(1)
    best=F(0)
    for h,dd in product((lower,hmax(R2[y],a)),(d-GAMMA-2*EPS,d-GAMMA+EPS)):
        w=lam2*h
        den=w*g2-k3*dd*dd
        assert den>0
        # Exact quadratic maximum, evaluated separately at both slope endpoints.
        best=max(best,k3+(w/2-k3*dd)**2/den)
    return best,d


@lru_cache(None)
def envelope(l,y,z,n,j,mode):
    lam1,lam2=((144000,612),(132000,612),(88500,569),(88500,569))[mode]
    k2,d2=second(y,lam2,mode>=2)
    q=Q[l,y]
    u=U[l,y]
    d,diff=drange(l,y,z,n,j)
    c0=absh(diff)
    c1=max(abs(d2+sign*EPS-a) for a in d for sign in SIGNS)
    rg=R1[l,y]
    div=3*(1-(abs(q)+EPS)**2)
    delta=(rg[0]-q-EPS,rg[1]-q+EPS)
    correction=hull((F(0),*(u*t/(div*(1-absh(rg)**2)) for t in delta)))
    outputs=[]
    for direction in SIGNS:
        plus=u*direction>0
        if mode==0:
            allowed=correction
        elif mode==1 or plus:
            allowed=F(),correction[1]
        else:
            allowed=F(),F()
        c10=max(abs(a+b) for a,b in product(diff,allowed))
        if mode<2 and direction<0:
            continue
        bounds=rg if mode<2 else ((q-EPS,rg[1]) if direction>0 else (rg[0],q+EPS))
        cap=delta[1] if direction>0 else -delta[0]
        cells=8 if mode==3 else 1
        for idx in range(cells):
            left,right=idx*cap/cells,(idx+1)*cap/cells
            limits=enlarge(hull(q+direction*x for x in (left,right))) if mode==3 else bounds
            base=hmin(limits,q) if mode>=2 else F(1)
            peak=hmax(limits,q)
            damping=G1
            direct=d[0]-u*q/(1-q*q)-100*EPS
            if mode==2 and not plus:
                damping=max(damping,direct)
            if mode==3:
                shift=(-abs(u)*peak*right/div if plus else abs(u)*left/10)
                damping=max(damping,direct+shift)
            for h in (base,peak):
                w=lam1*h
                linear=w*c10+2*k2*c0*c1
                quad=w*damping-k2*c1*c1
                assert quad>0
                outputs.append((left,right,linear,quad))
    return k2*c0*c0,outputs


def price(l,y,z,n,j,mode,index=None):
    constant,expr=envelope(l,y,z,n,j,mode)
    if mode==3:
        q=qrow(l)
        vm=tuple(v(l,y,z,grid(*q,n,k)) for k in (j,j+1))
        vb=tuple(v(l,y,z,grid(*q,n,k)) for k in (index,index+1))
        lo,hi=hull(a-b for a,b in product(vm,vb))
        vmin,vmax=max(F(0),lo,-hi),max(hi,-lo)
    best=F()
    for left,right,linear,quad in expr:
        center=linear/(2*quad)
        if mode==3:
            center=max(left/vmax,center)
            if vmin>0:
                center=min(right/vmin,center)
        best=max(best,center*(linear-quad*center))
    return constant+best


def local_constants():
    assert F(".82")**2/(1-F(".82")*EPS)<1
    assert field(F(".92")).upper()<F("1.6") and field(F(".76")).upper()<1
    assert field(R).upper()<F(".45") and 2*field(ALPHA[1]).upper()<F("1.45")
    A=1-F(".76")**2
    B=1-F(".92")**2
    assert 1/(3*A*B)<30
    assert (1+1/(3*A))/A+2*F(".76")*F("1.76")/(A*A)<30
    assert F(".00595")-2*30*EPS>G1
    h=F("2.6")
    assert (12+h*h)/(6+h*h)**2>F(".1")
    for y,z in PAIR:
        w,t=(S[0]+S[1],(S[0]-S[1])*y) if y==z else (S[2],F())
        step=F(".92")
        assert w*step+abs(t)<F(".56")
        assert w*F("1.6")+F(".56")/(1-step**2)<5
        lo,hi=map(F,WINDOW[y,z])
        polynomial=Curve(J[y,z])
        assert max(map(abs,J[y,z]))<4
        for rho in (F(),F(".72")):
            lower=[]
            higher=[]
            for j in range(32):
                a,b=F(j,32),F(j+1,32)
                row=polynomial.restrict(a,b)
                low=2*rho*field(lo+(hi-lo)*a).lower()-max(t.upper() for t in row.c)
                high=2*rho*field(lo+(hi-lo)*b).upper()-min(t.lower() for t in row.c)
                lower.append(low)
                higher.append(high)
            assert max(higher)-min(lower)<F("3.6")
    assert 2*F(".72")*F("1.6")+4<F("6.4")
    assert 4*F(".56")**2/B**2+2*F(".56")**2/B<60
    assert (F(".72")*F("1.92"))**2/(2*B)<7
    assert 10+2*F("1.45")*F(".72")+2*F(".45")*F(".72")<13
    assert F("132")*F("19.4")+F(".34")*66+66<3000
    theta=F(1,2**60)
    noise=F(7,10**13)
    h0=(F("1e-100")+theta*F(".7"))/(1-theta)
    bound=(3*h0+1228*F("1e-100")/(1-theta))/EPS
    bound+=(2*5400000*F("4.68")+3000)*noise+100*EPS+F("1e-35")
    assert (F(".000039")-bound)>0
    assert (F(".000039")-bound)**2>F("1.8")**2*F("4.68")*noise
    print("Motion, clipping, oscillation, Taylor and sample budget constants pass.",flush=True)


def tables():
    # These imports provide proposed upper bounds only. Independent rational
    # controls and the preceding arithmetic must be below each tabulated entry.
    sys.path.insert(0,str(ROOT/"mixture"))
    import projection
    import refine_projection
    for l,y in PAIR:
        value=max(price(l,y,z,1,0,0) for z in SIGNS)
        assert value<5400000
        print("Uniform projection class",l,y,"coefficient below",1+value//1,flush=True)
    for mode,n,fn in ((1,8,projection.KTABLE),(2,8,refine_projection.KTABLE2),
                      (3,64,refine_projection.KTABLE3)):
        count=0
        for l in SIGNS:
            rows=fn((1-l)//2,n)
            assert len(rows)==(n if mode<3 else n*n)
            for index,row in enumerate(rows):
                j=index if mode<3 else index//n
                h=None if mode<3 else index%n
                assert row[:2]==(grid(*qrow(l),n,j),grid(*qrow(l),n,j+1))
                if mode==3:
                    assert row[2:4]==(grid(*qrow(l),n,h),grid(*qrow(l),n,h+1))
                for (y,z),cap in zip(PAIR,row[-4:],strict=True):
                    tested=price(l,y,z,n,j,mode,h)
                    assert tested<cap,(mode,l,y,z,n,j,h,cap,float(tested))
                    count+=1
        print("Projection table",mode,"independent coefficient bounds",count,flush=True)


if __name__=="__main__":
    nested()
    local_constants()
    tables()
    print("PASS. All tested scalar and projection constants hold.")
