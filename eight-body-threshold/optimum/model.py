"""Bound the transverse graph and derivatives of the reduced scalar.
Each 9D rectangle represents a soft coordinate and eight independent masses.
Index 8 is the coordinate, 9..22 the 14 corrections. Row 14 is the scalar.
"""
from section import *
from grid import arr
import numpy as np
I=range(15)
def upward(x):
    return unit*(1+int(np.ceil(float(x)*2**64)))/2**64
def vmax(seq):
    r=upward(max(map(float,seq))*1.000000001)
    assert all(k<r for k in seq)
    return r
def vabs(c):return [abs(y) for y in c]
def vec(q,i):return q[2*i:2*i+2]
def norm(q):
    # Only used for upper bounds. The two components may contain zero.
    x,y=q
    return (x.abs_upper()**2+y.abs_upper()**2).sqrt().abs_upper()
def coeff(c,m=ones):
    # Adapt the transverse basis to this center and verify its rank through
    # invertibility of the projected matrix. c is a verified point.
    H,f,L=field(c,m)
    U0=arr(U.tolist())
    V=np.linalg.qr(U0)[0]
    with np.errstate(all='ignore'):
        _,O=np.linalg.eigh(V.T@arr(H.tolist())@V)
        guess=V@O
    V=Q*Mat(guess.tolist())
    VT=V.transpose()
    B=(VT*H*V).inv()*VT
    w=row(v)-row(v)*H*V*B
    R=Mat(B.tolist()+w.tolist())
    # x=c+G z, with G s-column the transverse response plus v
    S0=Mat([a+[-b] for a,b in zip((B*L).tolist(),(B*H*col(v)).entries())])
    GP=V*S0
    G=Mat([r[:8]+[r[8]+t]+z for r,t,z in zip(GP.tolist(),v,V.tolist())])
    linear=H*G-Mat([r+zeros(15) for r in L.tolist()])
    A1=R*linear
    # The signed quadratic (D2) and selected cubic (D3_ss) tensor.
    hess=[Mat(23,23) for _ in D]
    cubic=[zeros(23) for _ in D]
    rg=G.tolist(); rr=R.tolist()
    ed=[]
    for i,j in edges:
        a,b=dx(c,i,j);d=norm2(a,b)
        assert d>0
        k=1/d**3
        X=diff(rg[2*i],rg[2*j]);Y0=diff(rg[2*i+1],rg[2*j+1])
        dotr=[(a*x+b*y)/d**2 for x,y in zip(X,Y0)]
        xx,yy,ll=map(col,(X,Y0,dotr))
        shape=ll*ll.transpose()*15-(xx*xx.transpose()+yy*yy.transpose())*(3/d**2)
        ei=col(int(z==i) for z in Z)
        ej=col(int(z==j) for z in Z)
        al=dotr[8]
        p=[(X[8]*x+Y0[8]*y)/d**2 for x,y in zip(X,Y0)]
        for u,t,vec0 in [(0,a,xx),(1,b,yy)]:
            cross=vec0*ll.transpose()
            g=(shape*t-(cross+cross.transpose())*3)*k
            dg=(vec0-ll*(3*t))*k
            hi=ei*dg.transpose()
            hj=ej*dg.transpose()
            hess[2*i+u]-=g*m[j]+hj+hj.transpose()
            hess[2*j+u]+=g*m[i]+hi+hi.transpose()
            for l in Z:
                beta=dotr[l]
                g3=k*(t*(-105*al*al*beta+15*p[8]*beta+30*al*p[l])+
                      vec0[l,0]*(15*al*al-3*p[8])+2*vec0[8,0]*(15*al*beta-3*p[l]))
                cubic[2*i+u][l]-=m[j]*g3+int(j==l)*g[8,8]
                cubic[2*j+u][l]+=m[i]*g3+int(i==l)*g[8,8]
        A0=[norm(diff(scale(vec(r,i),m[j]),scale(vec(r,j),m[i]))) for r in rr]
        A1m=[norm(vec(r,i))+norm(vec(r,j)) for r in rr]
        lengths=[norm((x,y)) for x,y in zip(X,Y0)]
        supports=[[abs(x*ca+y*sa) for x,y in zip(X,Y0)] for ca,sa in directions]
        ed.append((d,supports,lengths,A0,A1m))
    D2=R*Mat([q.entries() for q in hess])
    D3=R*Mat(cubic)
    assert all(x.is_finite() for x in D3.entries())
    return (c,m,vecdot(R,f),A1, [Mat([[D2[i,23*u+j] for j in Z] for u in Z]) for i in I],D3,ed,G,V,S0)
cs=(A.pi()/24).cos()
directions=[((A.pi()*k/12).cos()/cs,(A.pi()*k/12).sin()/cs) for k in range(12)]
def edge_bounds(ed,widths,e):
    out=[]
    for d,supp,lengths,F,W in ed:
        rho=vmax([dot(g,widths) for g in supp])
        sep=d-rho; assert sep>0
        # Per projected row errors in F, D_xF, D_mF, D_xxF(through 1), D_xxF(through 0)
        b0=[f*4*rho**3/sep**5+w*3*e*rho**2/sep**4 for f,w in zip(F,W)]
        b1=[f*12*rho**2/sep**5+w*6*e*rho/sep**4 for f,w in zip(F,W)]
        bm=[w*3*rho**2/sep**4 for w in W]
        b2=[f*60*rho**2/sep**6+w*24*e*rho/sep**5 for f,w in zip(F,W)]
        bt=[f*24*rho/sep**5+w*6*e/sep**4 for f,w in zip(F,W)]
        out.append((lengths,b0,b1,bm,b2,bt))
    return out
def basebounds(payload,widths,e):
    c,m,f,L,H,_,ed,G,V,S0=payload
    E=edge_bounds(ed,widths,e)
    err=Mat([r[1] for r in E]).transpose()
    deriv=Mat([r[2] for r in E]).transpose()*Mat([r[0] for r in E])
    mix=Mat([r[3] for r in E]).transpose()
    # D2 absolute row variations over a box
    quadratic=Mat([vecdot(absolute(h),widths) for h in H])
    err0=vecdot(err,[unit]*len(ed))
    errors=[dot(r,widths)/2+t for r,t in zip(quadratic.tolist(),err0)]
    for i,row0 in enumerate(mix.tolist()):
        for k,(u,j) in enumerate(edges):
            deriv[i,u]+=row0[k];deriv[i,j]+=row0[k]
    var=quadratic+deriv
    return errors,var,E
