"""Independent local derivative and contraction audit for the 18 other shapes.
Uses the exact same roots, charts, predictor, hints, path contacts and proof engine.
Invoked from the root of the research package. No optional network files.
"""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from section import from_hints
import grid as g
from flint import arb as A, arb_mat as M, ctx
if not __debug__:raise RuntimeError("Keep assertions enabled")
assert ctx.prec==192
Z=range(23)
R=range(15)
P=range(16)
S=range(8)
def col(x):return M([[e] for e in x])
def length(a,b):return ((a.abs_upper())**2+(b.abs_upper())**2).sqrt()
def largest(v):
    return max(a.upper() for a in v)
dirs=[((A.pi()*i/12).cos(),(A.pi()*i/12).sin()) for i in range(12)]
def support(X,Y,w):
    return largest(sum(abs(x*a+y*b)*u for x,y,u in zip(X,Y,w)) for a,b in dirs)/(A.pi()/24).cos()
totals=[0,0,0]
def replay(payload,rad,hints,mass,r):
    c,n,b,L,Q,E,G=payload
    # Reassemble the physical force jet directly in radial and tangential coordinates.
    f=c[:]
    J=G.tolist()
    H=[M(23,23) for _ in P]
    X=G.tolist()
    w=[g.outwardguess(float(y)) for y in hints[1]]
    assert all(v>0 for v in w+r+rad+mass)
    assert sum(n[j]*mass[j//2]*c[j] for j in P).contains(0)
    for k in R:assert sum(n[j]*mass[j//2]*X[j][k+8] for j in P).contains(0)
    data=[]
    width=rad+r
    for j in S:
        for i in range(j):
            a=c[2*i]-c[2*j]
            b0=c[2*i+1]-c[2*j+1]
            d=(a*a+b0*b0).sqrt()
            assert d>0
            p=(a/d,b0/d)
            q=(-p[1],p[0])
            dx=[u-v for u,v in zip(X[2*i],X[2*j])]
            dy=[u-v for u,v in zip(X[2*i+1],X[2*j+1])]
            u=col(x*p[0]+y*p[1] for x,y in zip(dx,dy))
            v=col(x*q[0]+y*q[1] for x,y in zip(dx,dy))
            d1r=(-2*u)*(1/d**3)
            d1t=v*(1/d**3)
            d2r=(6*u*u.transpose()-3*v*v.transpose())*(1/d**4)
            d2t=(-3*u*v.transpose()-3*v*u.transpose())*(1/d**4)
            rho=support(dx,dy,width)
            sep=d-rho
            assert sep>0
            ww=support(dx[8:],dy[8:],w)
            data.append((i,j,sep,rho,ww))
            for k in [0,1]:
                h0=p[k]/d**2
                h1=d1r*p[k]+d1t*q[k]
                h2=d2r*p[k]+d2t*q[k]
                for ii,jj,sign in ((i,j,-1),(j,i,1)):
                    z=2*ii+k
                    f[z]+=sign*mass[jj]*h0
                    J[z][jj]+=sign*h0
                    for s in Z:J[z][s]+=sign*mass[jj]*h1[s,0]
                    H[z]+=h2*(sign*mass[jj])
                    for s in Z:
                        H[z][jj,s]+=sign*h1[s,0]
                        H[z][s,jj]+=sign*h1[s,0]
    # Left projection from the independently computed equations.
    vt=M([[mass[i//2]*X[i][k+8] for i in P] for k in R])
    B=(vt*M([row[8:] for row in J])).inv()*vt
    assert all(z.is_finite() for z in B.entries())
    err0=(B*col(f)).entries()
    err1=(M([[int(j==k+8) for j in Z] for k in R])-B*M(J)).tolist()
    err2=(B*M([h.entries() for h in H])).tolist()
    for k in R:
        assert abs(err0[k]).overlaps(b[k])
        assert all(abs(err1[k][j]).overlaps(L[k][j]) for j in Z)
        assert all(abs(err2[k][23*i+j]).overlaps(Q[k][i][j]) for i in Z for j in Z)
    totals[0]+=1
    totals[1]+=15*23*23
    # The projected correction map and its derivative must pass with independent errors.
    e=largest(rad)
    pos=[u+A(0,sum(abs(z)*d for z,d in zip(row,width)).abs_upper()) for u,row in zip(c,X)]
    torque=sum((mass[i]+A(0,e))*(pos[2*i]*n[2*i+1]-pos[2*i+1]*n[2*i]) for i in S)
    assert torque>0
    for k,row in enumerate(B.tolist()):
        b0=abs(err0[k])
        h=[sum(abs(err2[k][23*i+j])*width[i] for i in Z) for j in Z]
        image=b0+sum((abs(err1[k][j])+h[j]/2)*width[j] for j in Z)
        lip=sum((abs(err1[k][j+8])+h[j+8])*w[j] for j in R)
        for i,j,d,rho,ww in data:
            U=length(*(mass[j]*row[2*i+l]-mass[i]*row[2*j+l] for l in (0,1)))
            W=length(*row[2*i:2*i+2])+length(*row[2*j:2*j+2])
            image+=4*U*rho**3/d**5+3*e*W*rho**2/d**4
            lip+=(12*U*rho**2/d**5+6*e*W*rho/d**4)*ww
        assert image<r[k] and lip<w[k],(image/r[k],lip/w[k])
        totals[2]+=1

check=g.check
def hook(payload,rad,hints,mass):
    r=check(payload,rad,hints,mass)
    if r is not None:replay(payload,rad,hints,mass,r)
    return r
if __name__=='__main__':
    g.check=hook
    data=from_hints()
    assert sorted(data)==list(range(1,21))
    for j in sorted(set(data)-{9,14}):g.certify(data,j,3125,5001)
    print('PASS alternate jet, projected Hessian comparisons and independent row bounds. Leaves, coefficients, rows',totals)

