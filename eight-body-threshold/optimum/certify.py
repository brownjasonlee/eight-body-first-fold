"""Check the extremal eight-body mass contrasts, conditional only on the
mathematical arguments specified in PROOF.md. No public archive needed.
"""
from estimate import *
from branches import rotate,prove
import time
if not __debug__:raise RuntimeError
def contain(tube,s,m,x):
    # Chart coordinates of an independently enclosed point at exactly (s,m).
    # Its two affine constraints hold by construction, see PROOF.md.
    s0,r=tube
    c,mu,_,_,_,_,_,_,V,S0=r['p']
    p=diff(m,mu)+[s-s0]
    assert all(abs(a)<h for a,h in zip(p[:8],r['rad'][:8]))
    # Endpoint s membership follows from the integer mesh or a strict test.
    y=(V.transpose()*V).inv()*V.transpose()*col(diff(x,c))-S0*col(p)
    assert all(abs(z)<h for z,h in zip(y.entries(),r['r']))
def interior(tube,s,m,x):
    assert abs(s-tube[0])<tube[1]['rad'][8]
    contain(tube,s,m,x)
def bounds(x):return ('%.10g'%(float(x.lower())), '%.10g'%(float(x.upper())))
def tubes():
    tracks=[]
    last=None
    for i in range(56):
        start=unit*i/200
        mid=unit*(2*i+1)/400
        c=contact(mid)
        r=system(coeff(c),[unit*31/10000]*8+[unit/400])
        assert r is not None
        t=mid,r
        assert all(z.is_finite() for z in [r['g'],r['gs'],r['gss']]+r['gm'])
        assert all(z>0 for z in r['r']) and r['lip']<1
        if i<12:
            check='fall'
            assert r['gs']<-unit/200
        elif i<34:
            check='convex'
            assert r['gss']>unit/40
        else:
            check='rise'
            assert r['gs']>unit/200
        if i==55:assert r['g']>unit/1000
        oriented=[z if k in heavy else -z for k,z in enumerate(r['gm'])]
        if 21<=i<=25:
            assert r['gss']>7*unit/50
            assert all(unit/100<z<13*unit/100 for z in oriented)
            assert sum(oriented)>44*unit/100
        if i==23:
            assert all(z>unit*164/10000 for z in oriented)
            assert sum(oriented)<unit*484/1000
            print('mass derivatives at cell 23',*[bounds(z) for z in r['gm']])
        x=contact(start)
        contain(t,start,ones,x)
        if last is not None:contain(last,start,ones,x)
        else:contain(t,start,ones,reflex(x))
        print('cell',i,check,'g',*bounds(r['g']),'gs',*bounds(r['gs']),'gss',*bounds(r['gss']),'lip',float(r['lip']),flush=True)
        tracks.append(t)
        last=t
    assert len(tracks)==56 and all(t[1]["lip"]<unit/8 for t in tracks)
    print('PASS 56 cells, 55 internal joins and reflected seam. Largest Lipschitz bound',max(float(t[1]['lip']) for t in tracks))
    return tracks
def starts(tracks,data):
    # At s=0 reflection uniqueness implies g=0 at the equal-mass contact.
    a=contact(A(0))
    contain(tracks[0],A(0),ones,a)
    x=rotate(a,0)
    ref=center(data[14][0])
    prove(ref,A(0),unit/2**76)
    assert x[1].contains(0) and all(abs(j-k)<unit/2**76 for j,k in zip(x,ref))
    # For 9 use the certified equal solution, label and rotate, then link.
    assert len(data[9][1])==1 and len(data[14][1])==2 and perm in data[14][1]
    z=data[9][0]
    b=align([z[2*order[j//2]+j%2] for j in D])
    t9=coord(b)
    interior(tracks[41],t9,ones,b)
    assert unit*41/200<t9<unit*42/200
    print('PASS equal 14 at symmetry and equal 9 at',t9)
def corner(delta):
    e=delta/(2+delta)
    assert e>0 and e<unit*31/10000
    return [1+e if i in heavy else 1-e for i in S]
def minimum(tracks):
    # e is strictly increasing in delta. Check the complete critical bracket.
    left=A('0.006209553249300094054')
    right=A('0.006209553249300094055')
    assert left<right
    pivot=A('0.11765035518923213807')
    critical=tracks[23]
    assert unit*23/200+unit/500<pivot<unit*24/200-unit/500
    for idx,d in enumerate([left,right,left.union(right)]):
        m=corner(d)
        x=contact(pivot,m,r=unit/2**130 if idx<2 else unit/2**56)
        interior(critical,pivot,m,x)
        g,gs,dm=value(x,m)
        print('critical test',idx,'g',g,'gs',gs)
        if idx==0:
            assert g<0
        if idx==1:
            assert g-20*gs*gs>0 # g'' >= 1/40 throughout [.06,.17].
        if idx==2:
            assert abs(gs)<unit/1000000
    E=unit*31/10000
    el=left/(2+left)
    assert E-el<unit*484/10**8
    assert unit*484/1000*(E-el)<unit/400000
    assert 30*(E-el)<unit*146/10**6 and 30*(E-el)<el
    assert 3*13<44
    assert 30*164*unit/10000>unit*484/1000
    assert (unit/100)**2*7/100>unit/400000
    # The bracket on the minimizer guarantees s* in (0.117,0.118).
    assert pivot-unit*40/1000000>unit*117/1000
    assert pivot+unit*40/1000000<unit*118/1000
    print('PASS annulus. In the larger cube every positive-side turning zero has 3 h < D < 30 h for h > 0, D < 146 ppm, by the geometric argument.')
    print('PASS critical bracket',left,right,'and quantitative bounds beyond threshold.')
def main():
    t=time.monotonic()
    assert perm==tuple(perm) and all(perm[perm[i]]==i for i in S)
    assert len(heavy)==3 and set(heavy).isdisjoint(perm[i] for i in heavy)
    data=from_hints()
    tracks=tubes()
    starts(tracks,data)
    minimum(tracks)
    if '--pair-only' not in sys.argv:
        from grid import certify as certify_box
        targets=sorted(set(data)-{9,14})
        assert len(targets)==18
        for j in targets:certify_box(data,j,3125,5001)
        print('PASS other 18 families through 3125 ppm')
    print('PASS selected checks, %.2f seconds'%(time.monotonic()-t))
if __name__=='__main__':main()
