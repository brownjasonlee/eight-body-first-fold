"""Standalone recheck using rounded hints. No downloads, no NumPy or SciPy.
Run from this folder with Python and python-flint. Do not disable assertions.
"""
import json,sys,itertools,time
from pathlib import Path
import tubes,critical
import branches as br
if not __debug__:raise RuntimeError('Assertions must be enabled.')
root=Path(__file__).resolve().parent
def from_hints():
    hints=json.loads((root/'hints.json').read_text())
    assert len(hints)==20
    data={};moments=[]
    for i,row in enumerate(hints,1):
        assert len(row)==16 and all(type(n)==int for n in row) and row[1]==0
        c=br.point([br.A(n)/10**7 for n in row])
        if i==5:c[1::2]=[br.A(0)]*8
        for power in (76,135):br.prove(c,br.A(0),br.unit/2**power)
        x=br.pad(c,br.unit/2**135)
        if i!=5:assert any(abs(y)>br.unit/100 for y in x[1::2])
        I=sum(y*y for y in x)
        assert all(not I.overlaps(v) for v in moments)
        moments.append(I)
        group=br.perm_group(c,x)
        assert len(group)==len(set(group))>0 and tuple(range(8)) in group
        assert all(tuple(p[k] for k in q) in group for p,q in itertools.product(group,repeat=2))
        print('shape',i,'moment',I.str(18),'group',len(group))
        data[i]=(x,group)
    return data

def main():
    start=time.monotonic()
    data=from_hints()
    if '--reference' in sys.argv:
        public=br.roots(False)
        for i,(x,g) in data.items():
            y,G=public[i]
            assert set(g)==set(G)
            assert all(abs(a-b.mid())<br.unit/2**76 for a,b in zip(x,y))
        print('MATCH: all roots inside reference uniqueness boxes with same permutation groups')
    if '--roots-only' in sys.argv:return
    tubes.allpaths(data)
    if '--link' not in sys.argv:sys.argv.append('--link')
    critical.main(data)
    print('PASS, portable fold recheck in',round(time.monotonic()-start,2),'s')
if __name__=='__main__':main()
