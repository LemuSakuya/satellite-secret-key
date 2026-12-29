"""Rational local-mean square versus bridge penalty bounds for sharp.dat."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from functools import lru_cache
import importlib.util,sys
sys.dont_write_bytecode=True
if not __debug__:
    raise RuntimeError("Enable assertions")

path=Path(__file__).resolve().parents[1]/"root"/"sharp.py"
spec=importlib.util.spec_from_file_location("sharp",path)
sharp=importlib.util.module_from_spec(spec)
spec.loader.exec_module(sharp)
Q=sharp.Q
w=sharp.BRIDGE_WEIGHT
r=sharp.RHO
I=(0,1)
PAIRS=tuple(product(I, repeat=2))


def jensen_nodes(n):
    """Quadrature for the lower bound from conditional Jensen."""
    nodes=[]
    for i in range(n):
        a,b=F(i,n),F(i+1,n)
        mass=2*(b-a)-(b*b-a*a)
        point=((b*b-a*a)-2*(b**3-a**3)/3)/mass
        assert a<point<b
        nodes.append((mass,point))
    assert sum(m for m,x in nodes)==1
    return nodes


NODES=jensen_nodes(24)


@lru_cache(None)
def hess_lower(l,b0,b1,m0,m1):
    if l==0:
        # On the whole positive interval T''' has positive sign.
        assert 4*Q[l,1]-r[l]*(1+3*Q[l,0]**2)>0 or (
            4*Q[l,1]-r[l]*(1+3*Q[l,1]**2)>0 and
            4*Q[l,0]-r[l]*(1+3*Q[l,0]**2)>0)
        ans=F(0)
        for weight,s in NODES:
            x=m0+s*(b0-m0)
            ans+=weight*w[l]*(1-r[l]*x)/(1-x*x)**2
        return ans
    ans=F(0)
    for weight,s in NODES:
        x0,x1=m0+s*(b0-m0),m1+s*(b1-m1)
        z=max(x0,-x1,0)
        ans+=weight*w[l]*(1-r[l]*x1)/(1-z*z)**2
    return ans


@lru_cache(None)
def pi(l,b):
    p=(b-Q[l,1])/(Q[l,0]-Q[l,1])
    return p,1-p


@lru_cache(None)
def base_factor(l,y,z,b,m):
    u,v=Q[l,y],Q[l,z]
    if u+v<0:
        raise ValueError("Use the lower endpoints for the negative case")
    return ((1-u*u)*(1-v*v))**2/((1+u*v-b*(u+v))*(1+u*v-m*(u+v))**2)


def rectangle(l,b0,b1,m0,m1,weights):
    factors={}
    for y,z in PAIRS:
        if Q[l,y]+Q[l,z]>=0:
            coef=base_factor(l,y,z,b1,m1)
        else:
            assert l==1 and Q[l,0]==-Q[l,1]
            coef=base_factor(l,1-y,1-z,-b0,-m0)
        factors[y,z]=weights[2*y+z]*coef
    return max(sum(factors[y,z]*pi(l,b)[y]*pi(l,c)[z]
                   for y,z in PAIRS)/(1-b*c)
               for b,c in product((b0,b1),repeat=2))/hess_lower(l,b0,b1,m0,m1)


def certify(l,weights,bound,b0=None,b1=None,m0=None,m1=None,depth=0):
    if b0 is None:
        b0=m0=Q[l,1]
        b1=m1=Q[l,0]
    ratio=rectangle(l,b0,b1,m0,m1,weights)
    if ratio<bound:
        return 1,depth,ratio
    assert depth<24, (l,float(b0),float(m0),float(ratio))
    b=(b0+b1)/2
    m=(m0+m1)/2
    results=[certify(l,weights,bound,*bb,*mm,depth+1) for bb,mm in
             product(((b0,b),(b,b1)),((m0,m),(m,m1)))]
    return (sum(q[0] for q in results), max(q[1] for q in results),
            max(q[2] for q in results))


def main():
    assert all(0<rho<1 for rho in r)
    for l in I:
        items,depth,worst=certify(l,(1,1,1,1),F(".861"))
        print("Class",l,"certified ratio below .861 at",items,"boxes, depth",depth)
    print("All posterior square bounds passed")


if __name__=="__main__":
    main()
