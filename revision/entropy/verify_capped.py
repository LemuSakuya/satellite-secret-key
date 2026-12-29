"""Bridge-integrated bound using the capped physical projection.
Run with python3 -I -B verify_capped.py.
"""
from pathlib import Path
from fractions import Fraction as F
import sys
sys.dont_write_bytecode=True
if not __debug__:
    raise RuntimeError("Enable assertions")
sys.path.insert(0,str(Path(__file__).resolve().parent))
from verify_physical_scales import I,Q,THETA,certify,check_margins,integral
import refine_projection as ref

CLIP=800000
SCALES=365000000
SUBDIV=64

def check_weighted_boxes(table,n,cap):
    for l in I:
        low,high=Q[l,1],Q[l,0]
        def grid(j):
            return low+(high-low)*F(j,n)
        rows=table(l,n)
        assert len(rows)==n*n
        count=depth=0
        for j,(m0,m1,b0,b1,*weights) in enumerate(rows):
            k,h=divmod(j,n)
            assert (m0,m1,b0,b1)==(grid(k),grid(k+1),grid(h),grid(h+1))
            assert len(weights)==4 and min(weights)>0
            pieces,dep,ratio=certify(l,weights,F(cap),b0,b1,m0,m1)
            assert ratio<cap
            count+=pieces
            depth=max(depth,dep)
        print("Capped class",l,"bound",cap,"boxes",count,"depth",depth)


def main():
    assert ref.L1==88500 and ref.L2==569
    check_weighted_boxes(ref.KTABLE3,SUBDIV,CLIP)
    check_margins(F("1.1")*THETA,F("1e-27"))
    integral(CLIP,steps=SCALES)
    assert 2*(SCALES+2000)<740000000
    print("Capped certificate passed at exponent 740000000")


if __name__=="__main__":
    main()
