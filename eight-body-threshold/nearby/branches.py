"""Independent local audit of planar eight-body configurations and continuation.
Coordinates are indexed from zero. Body 0 lies on the positive horizontal axis.
Only rigorous Arb comparisons can authorize a claim. Decimal reports are illustrative.
"""
import json, math, itertools, hashlib, sys
from pathlib import Path
from flint import arb as A, arb_mat as Mat, ctx
ctx.prec=180
if not __debug__: raise RuntimeError("assertions required")
here=Path(__file__).resolve().parent
qfile=here.parent/'input'/'ccs.json'
ids=[19,12,9,18,10,16,5,17,20,15,6,13,2,14,11,7,8,1,4,3]
assert sorted(ids)==list(range(1,21))
unit=A(1)
eps=unit/10000000
S=range(8)
keep=[j for j in range(16) if j!=1]
edges=list(itertools.combinations(S,2))
eye=Mat([[int(i==j) for j in keep] for i in keep])
def col(x):return Mat([[v] for v in x])
def matrix(f,n,m):return Mat([[f(i,j) for j in range(m)] for i in range(n)])
def norm(x):return max((v.abs_upper() for v in x),key=lambda a:float(a))
def absum(v):return sum(t.abs_upper() for t in v)
def dx(x,i,j):
    return x[2*i]-x[2*j],x[2*i+1]-x[2*j+1]
def ds(x,i,j):
    a,b=dx(x,i,j)
    return a*a+b*b
def midpoint(m):return matrix(lambda i,j:m[i,j].mid(),m.nrows(),m.ncols())
def masses(delta):
    return A(0,delta) if delta>0 else A(0)
def value(x,e):
    """F(x,1+d) in F0(x) - P(x,M) d form, with d in [-e,e]^8."""
    f=list(x);M=8+8*masses(e)
    u=[sum(x[k::2])/8 for k in (0,1)]
    p=[[(x[2*j+(i%2)]-u[i%2])/M for j in S] for i in range(16)]
    for i,j in edges:
        a,b=dx(x,i,j);s=a*a+b*b
        if not s>0:raise ArithmeticError("collision")
        z=1/(s*s.sqrt())
        for k,v in enumerate([a*z,b*z]):
            f[2*i+k]-=v;f[2*j+k]+=v
            p[2*i+k][j]+=v;p[2*j+k][i]-=v
    return col(f[t] for t in keep),Mat([p[t] for t in keep])
def jac(x,e):
    """Jacobian in the gauge x[1]=0 of F_i=x_i + mean(x) - CM_m(x) - sum m_j g_ij."""
    m=1+masses(e);M=8*m
    D=unit/8-m/M
    j0=[[int(i==j)+(D if (i-j)%2==0 else A(0)) for j in range(16)] for i in range(16)]
    for i,j in edges:
        a,b=dx(x,i,j);s=a*a+b*b
        if not s>0:raise ArithmeticError("collision")
        z=m/(s*s.sqrt())
        w=3*z/s
        for k,l,v in [(0,0,z-w*a*a),(0,1,-w*a*b),(1,0,-w*a*b),(1,1,z-w*b*b)]:
            t,h=2*i+k,2*j+k
            j0[t][2*i+l]-=v;j0[t][2*j+l]+=v
            j0[h][2*j+l]-=v;j0[h][2*i+l]+=v
    return Mat([[j0[i][j] for j in keep] for i in keep])
def inverse(c):
    return midpoint(jac(c,A(0)).inv())
def pad(c,r):return [v+(A(0,r) if j!=1 else 0) for j,v in enumerate(c)]
def offset(c,e,B):
    f,p=value(c,e)
    return (B*f).entries(),[absum(row)*e for row in (B*p).tolist()]
def point(c):
    for j in range(4):
        d=iter((inverse(c)*value(c,A(0))[0]).entries())
        c=[A(0) if i==1 else (v-next(d)).mid() for i,v in enumerate(c)]
    return c
def cert(c,e,r,B=None):
    """Return outward bounds for the Newton image and infinity norm."""
    assert c[1].is_zero() and c[0]>1 and r<unit/20 and e<unit/1000
    if B is None:B=inverse(c)
    fc,dev=offset(c,e,B)
    X=pad(c,r)
    m=1+masses(e)
    assert X[0] > sum(m*v for v in X[0::2])/(8*m)
    T=eye-B*jac(X,e)
    a=[absum(row) for row in T.tolist()]
    image=[abs(f)+d+r*z for f,d,z in zip(fc,dev,a)]
    return image,a
def prove(c,e,r,B=None):
    im,lip=cert(c,e,r,B)
    # Per-row exact comparisons, independent of any approximated maximum.
    assert all(z<1 for z in lip) and all(y<r for y in im)
    return max(map(float,im))/float(r),max(map(float,lip))
def rotate(q,k):
    order=[k]+[j for j in S if j!=k]
    a,b=q[2*k:2*k+2];r=(a*a+b*b).sqrt()
    return [u for j in order for u in [(a*q[2*j]+b*q[2*j+1])/r,(a*q[2*j+1]-b*q[2*j])/r]]
def perm_group(c,q):
    """All distance-compatible permutations must pass a strict containment test."""
    dd={(i,j):ds(q,i,j) for i in S for j in S}
    def visit(seq):
        i=len(seq)
        if i==8:
            yield tuple(seq)
            return
        for j in S:
            if j not in seq and all(dd[i,l].overlaps(dd[j,t]) for l,t in enumerate(seq)):
                yield from visit(seq+[j])
    group=list(visit([]))
    for p in group:
        v=rotate([q[2*j+k] for j in p for k in [0,1]],0)
        assert any(all(abs((w if i%2==0 else sign*w)-c[i])<unit/2**76 for i,w in enumerate(v)) for sign in [1,-1])
    return group
def roots(verbose=True):
    assert hashlib.sha256(qfile.read_bytes()).hexdigest()=="47c62db947fca6f65e5415ec839a2dd34d2f8e47fa6c523cb0e225a5254a29be"
    coords=json.loads(qfile.read_text(),parse_float=str)['ccs']
    assert len(coords)==20
    seen={};out={}
    for label,xx in zip(ids,coords):
        ref=[(A(a),A(b)) for row in xx for a,b in row]
        c=point([((a+b)/2).mid() for a,b in ref])
        if label==5:c[1::2]=[A(0)]*8
        for power in (76,135):prove(c,A(0),unit/2**power)
        q=pad(c,unit/2**135)
        assert all((i==1 and a==0 and b==0) or (a<v and v<b) for i,((a,b),v) in enumerate(zip(ref,q)))
        I=sum(a*a for a in q)
        assert all(not I.overlaps(v) for v in seen.values())
        seen[label]=I
        if label==5:assert all(v.is_zero() for v in c[1::2])
        else:assert any(abs(v)>unit/100 for v in q[1::2])
        group=perm_group(c,q)
        out[label]=(q,group)
        if verbose:print('root',label,'I',I.str(16),'permutations',len(group))
    return out

def atlas(data,e,verbose=False):
    """Prove branches in all anchor gauges usable for a global box."""
    charts=[]
    for label,(q,grp) in sorted(data.items()):
        for k in S:
            x,y=q[2*k:2*k+2]
            if x*x+y*y< A("1.28")**2:continue
            w=rotate(q,k)
            c=[v.mid() if i!=1 else A(0) for i,v in enumerate(w)]
            B=inverse(c)
            for n in range(8,35):
                r=unit/2**n
                im,L=cert(c,e,r,B)
                if all(z<1 for z in L) and all(v<r for v in im):break
            else:raise ArithmeticError((label,k,"no mass tube"))
            assert all(abs(v-u)<r for v,u in zip(w,c))
            if verbose:print(label,k,n,round(max(map(float,im))/float(r),5),round(max(map(float,L)),6))
            charts.append((label,k,c,r))
    assert {row[0] for row in charts}==set(ids)
    return charts

if __name__=="__main__":
    data=roots()
    box=atlas(data,eps,True)
    print('PASS',len(data),'roots, 190 separated pairs,',len(box),'anchor charts')
