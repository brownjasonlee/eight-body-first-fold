"""A fixed symmetry-adapted section of the normalized eight-body equations.
The section is defined by integers. No numeric eigenvector is trusted.
"""
from pathlib import Path
import sys
base=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(base/'fold'))
from portable import from_hints
from grid import field,dot,rot,norm2
from branches import A,Mat,ctx,edges,S,col,matrix,midpoint,dx,unit,absum
if not __debug__:raise RuntimeError('assertions must be enabled')
ctx.prec=256 if "--high-precision" in sys.argv else 192
D=range(16);T=range(14);P=range(9);Y=range(9,23);Z=range(23)
perm=(5,6,2,7,4,0,1,3)
heavy=(0,1,7)
order=(0,7,5,6,2,1,3,4)
assert sorted(order)==list(S)
def reflex(q):return [(-1)**j*q[2*perm[j//2]+j%2] for j in D]
def eye(d):return matrix(lambda j,k:int(j==k),d,d)
def row(q):return Mat([q])
def absolute(M):return Mat([[abs(z) for z in r] for r in M.tolist()])
def zeros(n):return [A(0) for _ in range(n)]
def vecdot(V,x):return (V*col(x)).entries()
def number(z):return A(z)/2**36
def size(q):return max(map(lambda z:abs(float(z)),q))
def join(a,b):return [x+y for x,y in zip(a,b)]
def diff(a,b):return [x-y for x,y in zip(a,b)]
def scale(a,y):return [x*y for x in a]
def center(a):return [x.mid() for x in a]
def ball(a,r):return [x+A(0,r) for x in a]
def symmetric(r):return A(0,r.abs_upper())
c0=list(map(number,[-79990157335,-96650863932,44433705992,-95165936268,38790331396,0,-42219443359,36523869195,116761458009,0,-79990157335,96650863932,44433705992,95165936268,-42219443359,-36523869195]))
a0=list(map(number,[-14842520281,8342182335,5880298634,-10863273456,0,-39156359929,2301699961,-1812131025,0,47822804222,14842520281,8342182335,-5880298634,-10863273456,-2301699961,-1812131025]))
assert reflex(c0)==c0 and reflex(a0)==[-z for z in a0]
n=rot(c0)
nn=dot(n,n)
v=diff(a0,scale(n,dot(a0,n)/nn))
vv=dot(v,v)
assert vv>A('0.999') and nn>15
# Exact projected standard coordinate vectors form a basis. Choose the two
# eliminated coordinates by the largest 2x2 minor of [n,v].
Q=eye(16)-col(n)*row(n)*(1/nn)-col(v)*row(v)*(1/vv)
j0,k0=max(((i,j) for i in D for j in range(i)),key=lambda z:abs(float(n[z[0]]*v[z[1]]-n[z[1]]*v[z[0]])))
assert abs(n[j0]*v[k0]-n[k0]*v[j0])>unit/10
axes=[j for j in D if j not in (j0,k0)]
U=matrix(lambda j,k:Q[j,axes[k]],16,14)
UT=U.transpose()
def coord(x):return dot(x,v)/vv
def align(x):
    a=dot(c0,x);b=dot(n,x)
    d=norm2(a,b)
    assert d>1
    return scale(diff(scale(x,a),scale(rot(x),b)),1/d)
def pos(s,q):return join(join(c0,scale(v,s)),vecdot(U,q))
ones=[unit]*8
def equation(s,m,q):
    x=pos(s,q)
    H,f,L=field(x,m)
    return UT*H*U,UT*col(f),x,H,f,L
def seed(s,m,q=None):
    q=zeros(14) if q is None else center(q)
    for k in range(10):
        H,f,*_=equation(s,m,q)
        step=H.solve(f).entries()
        q=center(diff(q,step))
        if size(step)<1e-33:break
    return q
def contact(s,m=ones,q=None,r=unit/2**130):
    """Point (or very narrow interval) section solved in the fixed U basis."""
    q=seed(s,m,q)
    H,f,*_=equation(s,m,q)
    E=midpoint(H.inv())
    y=ball(q,r)
    J,g,x,DF,F,L=equation(s,m,y)
    R=eye(14)-E*J
    assert all(abs(a)+r*absum(b)<r for a,b in zip((E*f).entries(),R.tolist()))
    return x
def value(x,m):
    H,f,L=field(x,m)
    B=(UT*H*U).inv()*UT
    w=row(v)-row(v)*H*U*B
    return dot(f,v),(w*H*col(v))[0,0],(-(w*L)).entries()
def test():
    print('minor',j0,k0)
    for s in ['0','.06','.11765035519','.17','.28']:
        x=contact(A(s))
        print(s,'g,g_s',value(x,ones)[:2])
if __name__=='__main__':test()
