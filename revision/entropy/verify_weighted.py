"""Rational checks for weighted-scales.md. Run python3 -I -B verify_weighted.py."""
from fractions import Fraction as R
import importlib.util
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Enable assertions")

sys.dont_write_bytecode = True
path = Path(__file__).resolve().parents[1] / "network" / "verify_direct.py"
spec = importlib.util.spec_from_file_location("direct_checker", path)
dc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(dc)

B = 3 * 10**20
h = 37
theta = R(1, 2**h)
eps = R(1, 25000)
d = R("1e-100")
rho = (d + R(".694") * theta)/(1 - theta)
K = R(".000673")
a = R(".000030")
g = R("2.35")
c = R("4.19e-8")
s = R("1.082")
assert 3*(B+1000) < 10**21 and 10**4 * R(1, 2**1000) < d
assert dc.H(R(".93")) * 2 + dc.tol < R("3.4")
assert R("1.52931") * R("1.544454490") > g
assert R(h, B - h + 1) / (a*g) < c*c
assert R("2.34") < 2*s*s
assert 12501 < 112**2
upper = (c*(a+g*K))**2
assert upper < R("5e-21") and 33*upper < R("2e-19")
linear = 2 * R("3.4") * (7+113)
assert linear == 816
assert 4*d/(1-theta) + R("27.2e-50") < R("1e-47")
fraction = linear * s * c / eps
assert fraction < R(".93")
fixed = ((3*rho + R("1e-47"))/eps + R(".116")*eps
         + R("1.545")*(R(".04")*eps+R("1e-38"))
         + 100*R("2e-19") + 10*d)
assert fixed + a < R(".00003837")
print("Number of starting scales", B-h+1)
print("Uniform bound on the selected derivative difference", float(upper))
print("Fraction of the available scale-dependent margin used", float(fraction))
print("Scale-independent cost plus reserved margin", float(fixed + a))
print("All rational checks passed for the 2^(-10^21) separation")
