"""Illustrative sections sampled after the proof. Never read by the checker."""
from pathlib import Path
import sys,json
d=Path(__file__).resolve().parent
sys.path.insert(0,str(d.parent))
from certify import *
x0=A('0.11765035518923213807')
delta=A('0.0062095532493000940546')
m=corner(delta)
def sample(s,r):
    x=contact(s,r)
    f=dot(v,field(x,r)[1])
    return float(f*1000),list(map(float,x))
q=[[float(s),sample(s,ones)[0],sample(s,m)[0]] for s in (i*unit/1000 for i in range(-280,281,2))]
shapes=[sample(A('0.2063320155133877676'),ones)[1],sample(x0,m)[1],sample(A(0),ones)[1]]
(d/'plots.json').write_text(json.dumps(dict(curves=q,shapes=shapes,turn=float(x0),heavy=list(heavy)),separators=(',',':')))
print('figures',len(q),[min(c[i] for c in q) for i in (1,2)],[max(c[i] for c in q) for i in (1,2)])
