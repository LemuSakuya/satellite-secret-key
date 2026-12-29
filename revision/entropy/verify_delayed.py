"""Arithmetic for delayed regeneration. Run python3 -I -B verify_delayed.py."""
from fractions import Fraction as F
from pathlib import Path
import sys
sys.dont_write_bytecode=True
if not __debug__:
    raise RuntimeError("Enable assertions")
sys.path.insert(0,str(Path(__file__).resolve().parent))
from verify_physical_scales import check_margins,TINY,THETA,sharp


def main():
    beta=F(1,2**2000)
    root=F(1,2**1000)
    assert root*root==beta
    assert 450/2<16**2
    eta=17*root
    assert 15*root+5*beta<eta
    assert 3*10**6*beta+8*eta<TINY
    assert 50*beta**2+8*beta+8*eta<TINY
    assert 10*(5500*root+eta)<TINY
    assert 4*eta<F("1e-140")**2
    leakage=F("1e-140")/(THETA/10)
    assert 2*leakage<F("1e-59")**2
    assert 10*(2*eta+F("1e-59")+30*root+9*beta)<F("1e-57")
    assert 2*F("1.5")*(sharp.ah(F(".76"))+F("1e-26")+F(".68")/(1-F(".76")**2))<10
    assert F("1.671")*F("1e-28")+4*10**6*F("1e-57")<F("1e-27")
    check_margins(theta=F(11,10)*THETA, prior_error=F("1e-27"))
    assert 2*(795000000+2000)<1600000000
    print("Delayed regeneration and the enlarged erasure interval passed")


if __name__=="__main__":
    main()
