"""State-sensitive bridge budget and weighted scale integral.

Run with python3 -I -B verify_physical_scales.py. The independent scalar
and projection certificates are prerequisites, not rerun in this file.
"""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import sys
sys.dont_write_bytecode=True
if not __debug__:
    raise RuntimeError("Enable assertions")
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
sys.path.insert(0,str(HERE.parent/"mixture"))
from verify_penalty import Q, sharp, certify, I
import projection

T=F("1e-10")
H=60
THETA=F(1,2**H)
TINY=F("1e-100")
K=F(".00151433")
A=F(".00005029")
KAPPA=F(".861")
BB=F("1.671")
M=1810000
B=795000000

def check_table(table, cap):
    for l in I:
        expected=Q[l,1]
        total=depth=0
        for lo,hi,*weights in table(l):
            assert expected==lo and lo<hi
            expected=hi
            assert len(weights)==4 and min(weights)>0
            n,h,top=certify(l,weights,F(cap),Q[l,1],Q[l,0],lo,hi)
            assert top<cap
            total+=n
            depth=max(depth,h)
        assert expected==Q[l,0]
        print("Weighted class",l,"ratio below",cap,"at",total,"boxes, depth",depth)


def verify_bridge():
    p=sharp
    weight=p.BRIDGE_WEIGHT[0]
    mu=p.MU[0]
    budget=p.P*weight*(mu-p.RHO[0])*(2*p.ah(p.R)-p.ah(mu)+F("1e-26"))
    assert budget<F(".001514324")
    assert budget+T+F("1e-34")<K
    assert all(1<w<F("1.5") for w in p.BRIDGE_WEIGHT)
    for l in I:
        assert 0<p.RHO[l]<1
        assert (F("2.25")-p.BRIDGE_WEIGHT[l])**2<p.BRIDGE_WEIGHT[l]**2*(1-p.RHO[l]**2)
        for y in I:
            assert abs(p.BRIDGE_WEIGHT[l]*(p.RHO[l]-Q[l,y]))<F(".4")
    sign=sum(q*v for q,v in zip(p.PROB,p.A))
    assert sign>F(".00005032188")
    return sign


def check_margins(theta=THETA, prior_error=F(0)):
    sign=verify_bridge()
    h=(TINY+theta*F(".694"))/(1-theta)
    q=TINY/(1-theta)
    base=(3*h+(4+2*612)*q)/T+100*T+F("1e-35")+T+F("1e-37")+10*TINY
    assert base+A+prior_error<sign
    assert BB**2>F("1.8")**2*KAPPA
    assert F(3000)/F("2.25") < 1334
    print("Available scalar margin exceeds",float(A),"with overhead",float(base))


def integral(cap, steps=B, a=A, linear=BB, budget=K, h=H):
    C=F(2*cap+1334)
    def bracket(offset):
        value=linear**2+4*C*offset
        mul=10**24
        k=isqrt((value*mul**2)//1)
        lo=F(k,mul)
        hi=F(k+1,mul)
        assert lo*lo<=value<hi*hi
        return (lo-linear)/(2*C),(hi-linear)/(2*C)
    x=bracket(a)[0]
    y=bracket(a+budget)[1]
    assert 0<x<y
    z=(y-x)/(y+x)
    assert 0<z<F(".95")
    log_upper=2*(sharp.ah(z)+F("1e-26"))
    bound=h*(linear*(1/x-1/y)+2*C*log_upper)
    print("Threshold for starting scales strictly below",bound//1+1)
    assert bound<steps-h+1
    return bound


def main():
    assert projection.WEIGHTS[1]<=612
    check_table(projection.KTABLE,M)
    check_margins()
    bound=integral(M)
    assert bound<793000000
    assert 3*(B+1000)<2400000000
    assert F(10**4,2**1000)<TINY
    print("Physical weighted certificate passed at exponent 2400000000")


if __name__=="__main__":
    main()
