"""Verify sufficient constants in the five-cell stationarity window.
The primary proof supplies the joins, bracket, and single critical minimum.
This re-evaluates only the extra inequalities for the radial description.
"""
from pathlib import Path
from fractions import Fraction as Q
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from estimate import unit,heavy,system,coeff,contact

if not __debug__:raise RuntimeError("Enable assertions")
for j in range(21,26):
    g=system(coeff(contact(unit*(2*j+1)/400)),[unit*31/10000]*8+[unit/400])
    signed=[v if k in heavy else -v for k,v in enumerate(g['gm'])]
    assert g['gss']>unit*14/100
    assert all(unit/100 < v < unit*13/100 for v in signed)
    assert sum(signed)>unit*44/100
    if j==23:
        assert all(v>unit*164/10000 for v in signed)
        assert sum(signed)<unit*484/1000
    print('PASS cell', j, 'gss lower',float(g['gss'].lower()), 'signed sum',float(sum(signed).lower()),float(sum(signed).upper()))
E=Q(31,10000)
lo=Q("0.006209553249300094054")
emin=lo/(2+lo)
assert 0<E-emin<Q(5,10**6)
pivot=Q("0.11765035518923213807")
assert Q(".117")<pivot-Q(40,1000000)<pivot+Q(40,1000000)<Q(".118")
assert Q(".484")*(E-emin)<Q(".0000025")<Q(".14")*Q(".012")**2/2
assert Q(".484")/Q(".0164")<30 and Q(".44")/Q(".13")>3
assert 30*(E-emin)<Q(".000146")<emin
print("PASS curvature, corners, displacement, and separation constants")
