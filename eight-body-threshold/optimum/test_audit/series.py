"""Independent Arb directional power-series audit of the projected tensors.
Uses one-dimensional series and polarization instead of tensor formulas.
Run with assertions enabled. Python 3.9+, NumPy, python-flint 0.6.
"""
import sys, time
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from estimate import (A,Mat,col,row,unit,zeros,n,v,vv,dot,ones,contact,coeff,
                      system,heavy)
if not __debug__:raise RuntimeError("assertions must be enabled")

def series(x,h,m,dm):
    """First three derivatives of F(x+t h,m+t dm) at zero."""
    f=[x[:],h[:],zeros(16),zeros(16)]
    for i in range(8):
        for j in range(i):
            a=x[2*i]-x[2*j]
            b=x[2*i+1]-x[2*j+1]
            c=h[2*i]-h[2*j]
            d=h[2*i+1]-h[2*j+1]
            u=a*a+b*b
            w=a*c+b*d
            z=c*c+d*d
            R=[1/(u*u.sqrt())]
            for k in range(1,4):
                R.append(-((2*k+1)*w*R[k-1]+((k+1)*z*R[k-2] if k>1 else 0))/(k*u))
            for l,(p,q) in enumerate([(a,c),(b,d)]):
                before=A(0)
                for k in range(4):
                    now=R[k]*p+(R[k-1]*q if k else 0)
                    f[k][2*i+l]-=m[j]*now+dm[j]*before
                    f[k][2*j+l]+=m[i]*now+dm[i]*before
                    before=now
    return [col(z)*j for z,j in zip(f,[1,1,2,6])]

def compare(x,y):
    assert len(x)==len(y)
    for a,b in zip(x,y):
        assert a.overlaps(b), (a,b)
        assert a.rad()<unit/2**72 and b.rad()<unit/2**72

def audit(p):
    c,m,f,L,H,C,_,G,V,_=p
    # Invert the complete bordered matrix after independently differentiating
    # the 14 V-columns. For R row 14 require w*v=v*v and w*n=0.
    hv=[series(c,q,m,zeros(8))[1].entries() for q in V.transpose().tolist()]
    K=Mat(hv+[v,n]).transpose().inv().tolist()
    R=Mat(K[:14]+[[z*vv for z in K[14]]])
    Gt=G.transpose().tolist()
    def directional(i,k=None,sign=1):
        a=Gt[i][:]
        b=[A(int(i==j)) for j in range(8)]
        if k is not None:
            a=[u+sign*t for u,t in zip(a,Gt[k])]
            if k<8:b[k]+=sign
        return [R*d for d in series(c,a,m,b)]
    unitcols=[directional(i) for i in range(23)]
    compare(unitcols[0][0].entries(),f)
    for i in range(23):
        _,d1,d2,d3=unitcols[i]
        compare(d1.entries(),[L[l,i] for l in range(15)])
        compare(d2.entries(),[h[i,i] for h in H])
        mixed=(directional(8,i)[3]-directional(8,i,-1)[3]-d3*2)*(unit/6)
        compare(mixed.entries(),[C[l,i] for l in range(15)])
        for j in range(i):
            d=(directional(i,j)[2]-d2-unitcols[j][2])*(unit/2)
            compare(d.entries(),[h[i,j] for h in H])
            compare(d.entries(),[h[j,i] for h in H])

def main():
    start=time.monotonic()
    edges=[0,12,23,33,55]
    if '--all' in sys.argv:edges=range(56)
    for k in edges:
        s=unit*(2*k+1)/400
        p=coeff(contact(s))
        audit(p)
        print('PASS series and polarization slab',k,'elapsed',round(time.monotonic()-start,2),flush=True)
    print('PASS',len(edges),'slabs',len(edges)*15*(1+23+23*23+23),'overlapping Arb coefficient pairs.')
if __name__=='__main__':main()
