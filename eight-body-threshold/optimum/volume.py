"""Uniform independent targets, all labelings. Two new local sections and
the chamber-volume formula proved in topology/VOLUME.md."""
from certify import *
from math import prod,comb,factorial
def oriented(r):
    v=[z if j in heavy else -z for j,z in enumerate(r['gm'])]
    assert all(z>unit/100 for z in v)
    return v
def rate(a,total):
    tails=[]
    for J in (heavy, sorted(set(S)-set(heavy))):
        t=sorted((a[j] for j in J),key=float,reverse=True)
        assert all(x>y for x,y in zip(t,t[1:]))
        tails+=[sum(t[j:]) for j in range(len(t))]
    assert len(tails)==8 and comb(8,3)*factorial(3)*factorial(5)==factorial(8)
    return total**8/prod(tails)
def probability(tracks):
    p=A('0.11765035518923213807')
    L=A('0.006209553249300094054')
    U=A('0.006209553249300094055')
    F=L.union(U)
    E=unit*31/10000
    q=unit*147/10**6
    # Rounded interval for h, containing E - e* by monotonicity.
    h=E-F/(2+F)
    assert h>0 and 30*h+unit/10**19<q<E
    m=corner((L+U)/2)
    X=contact(p,m)
    interior(tracks[23],p,m,X)
    mid=contact(p,corner(F),r=unit/2**56)
    interior(tracks[23],p,corner(F),mid)
    assert abs(value(mid,corner(F))[1])<unit/10**9
    narrow=unit*5/10**8
    wide=unit*15/10000
    assert unit*40/10**9<narrow<wide and p-wide>unit*115/1000 and p+wide<unit*120/1000
    # Intersect both new cells with the old cube. The intersection is convex.
    V=coeff(X,m)
    low=system(V,[q]*8+[narrow])
    high=system(V,[q]*8+[wide])
    for box in (low,high):
        interior((p,box),p,m,X)
    assert abs(low['gs'])<unit*32/100000
    assert high['gss']>unit*24/100 and unit*24/100*wide>unit*32/100000
    print('PASS two new sections meet the original graph. Tight derivative bounds.',
          low['gs'].str(5),high['gss'].str(5))
    # At every positive-side fold in the cube:
    # a_lo.d <= S_hi h from the original minimizer,
    # a_hi.d >= S_lo h from the moving minimizer.
    narrow_d=oriented(low);wide_d=oriented(high)
    a_lo=[x.lower() for x in narrow_d]
    a_hi=[x.upper() for x in wide_d]
    shi=sum(narrow_d).upper()
    slo=sum(wide_d).lower()
    assert all(x>0 and x<y and x*30>shi for x,y in zip(a_lo,a_hi))
    assert 0<slo<shi
    print('outer',*[float(z) for z in a_lo],float(shi))
    print('inner',*[float(z) for z in a_hi],float(slo))
    Plo=rate(a_hi,slo)*(h/(2*E))**8
    Phi=rate(a_lo,shi)*(h/(2*E))**8
    print('lower',Plo.str(16),'upper',Phi.str(16))
    assert unit*6/10**20<Plo<Phi<unit*76/10**21
    print('PASS 6.0e-20 < P < 7.6e-20, iid uniform [0.9969,1.0031], straight paths from equality, any labeled start among the twenty.')
if __name__=='__main__':
    t=tubes()
    starts(t,from_hints())
    minimum(t)
    probability(t)
