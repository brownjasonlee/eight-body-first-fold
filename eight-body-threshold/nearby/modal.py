"""Quantitative persistence for arbitrary mass perturbations on the 20 charts.
Use the first-order mechanical response as predictor, then project the full
second derivative onto the eigenmodes before bounding absolute values.
"""
from branches import *
import numpy as np
import time
if not __debug__:raise RuntimeError
M=range(15);P=range(16);D=range(23)
def norm2(x,y):return (x*x+y*y).sqrt()
def vec(r,j):return r[2*j],r[2*j+1]
def arr(y):return np.array([[float(x) for x in r] for r in y])
def outwardguess(v):
    return A(math.ceil(v*2**54)+1)/2**54
def gauge(q):
    c=[x.mid() for x in q]
    H=matrix(lambda i,j:int(i==j),16,16)
    f=c[:]
    L=Mat(16,8)
    for i,j in edges:
        a,b=dx(c,i,j);v=norm2(a,b);k=1/v**3
        for u,z in enumerate((a,b)):
            f[2*i+u]-=k*z;f[2*j+u]+=k*z
            L[2*i+u,j]+=k*z;L[2*j+u,i]-=k*z
            for h,y in enumerate((a,b)):
                g=k*(int(u==h)-3*z*y/v**2)
                for l,m in ((i,j),(j,i)):
                    H[2*l+u,2*l+h]-=g;H[2*l+u,2*m+h]+=g
    w,U=np.linalg.eigh(arr(H.tolist()))
    ids=sorted(P,key=lambda i:abs(w[i]))
    V=Mat(np.array(U[:,ids[1:]]).tolist())
    n=Mat([list(map(float,U[:,ids[0]]))])
    # Define the physical slice n (x-c)=0 exactly. Make a verified interval
    # basis of ker(n) by orthogonal projection of the numerical columns.
    V=V-n.transpose()*(n*V)*(1/(n*n.transpose())[0,0])
    # Rigorous inverse, so V is injective, ker(B) is exactly span(n).
    B=(V.transpose()*H*V).inv()*V.transpose()
    S0=midpoint(B*L)
    W=V*S0
    A1=matrix(lambda i,j: W[i,j] if j<8 else V[i,j-8],16,23)
    I=matrix(lambda i,j:int(j==i),15,15)
    T=I-B*H*V
    P0=B*L-S0+T*S0
    lin=matrix(lambda i,j:abs(P0[i,j] if j<8 else T[i,j-8]),15,23)
    # Transversality at the equal-mass witness and its tiny rotation into slice.
    nv=n.entries();rot=lambda x:[v for i in range(8) for v in (-x[2*i+1],x[2*i])]
    dot=lambda x,y:sum(a*b for a,b in zip(x,y))
    if dot(nv,rot(c))<0:nv=[-x for x in nv]
    assert dot(nv,rot(c))>1 and abs(dot(nv,[x-y for x,y in zip(q,c)]))<unit/2**126
    # Enclose the rotated witness in a tiny tube around c. An O(2^-120)
    # rotation changes each coordinate by <2^-116 for these shapes.
    assert all(abs(x)<4 for x in q)
    assert dot(nv,rot(q))>1 and abs(dot(nv,q))<100
    vinv=(V.transpose()*V).inv()*V.transpose()
    assert all(absum(row)<100 for row in vinv.tolist())
    return c,V,B,nv,[abs(x) for x in (B*col(f)).entries()],lin,A1

def coefficients(q):
    c,V,B,n,constant,lin,G=gauge(q)
    A2=Mat(16,23*23)
    rb=B.tolist(); rg=G.tolist()
    E=[];dirs=[]
    for j in range(12):
        t=A.pi()*j/12
        dirs.append((t.cos()/((A.pi()/24).cos()),t.sin()/((A.pi()/24).cos())))
    for i,j in edges:
        a,b=dx(c,i,j);d=norm2(a,b);k=1/d**3
        X=[u-v for u,v in zip(rg[2*i],rg[2*j])]
        Y=[u-v for u,v in zip(rg[2*i+1],rg[2*j+1])]
        L=[(a*x+b*y)/d**2 for x,y in zip(X,Y)]
        for u in D:
            for v in D:
                t=15*L[u]*L[v]-3*(X[u]*X[v]+Y[u]*Y[v])/d**2
                for m,Rm,Q in [(0,a,X),(1,b,Y)]:
                    g=k*(t*Rm-3*(Q[u]*L[v]+Q[v]*L[u]))
                    g1=k*(Q[v]-3*Rm*L[v])
                    g2=k*(Q[u]-3*Rm*L[u])
                    A2[2*i+m,23*u+v]+=g+(g1 if u==j else 0)+(g2 if v==j else 0)
                    A2[2*j+m,23*u+v]-=g+(g1 if u==i else 0)+(g2 if v==i else 0)
        # Directional supports of the planar edge-displacement zonotope.
        supp=[[abs(x*s+y*t) for x,y in zip(X,Y)] for s,t in dirs]
        W=[norm2(X[l+8],Y[l+8]) for l in M]
        E.append((d,supp,W,[norm2(*dx(row,i,j)) for row in rb],
                  [norm2(*vec(row,i))+norm2(*vec(row,j)) for row in rb]))
    H2=B*A2
    Q=[[[abs(H2[l,23*u+v]) for v in D] for u in D] for l in M]
    return c,n,constant,lin.tolist(),Q,E,G

def approx(payload,e):
    c,n,b,L,Q,E,G=payload
    d,s,W,F,A=zip(*E)
    b=np.array(list(map(float,b)));L=arr(L);d=np.array(list(map(float,d)))
    Q=np.array([arr(r) for r in Q]);s=np.array([arr(z) for z in s]);F=arr(F).T;A=arr(A).T;W=arr(W)
    r=np.zeros(15)
    for it in range(200):
        x=np.r_[np.full(8,e),r]
        t=(s@x).max(axis=1)
        if np.min(d-t)<0.3:return None
        rem=F@(4*t**3/(d-t)**5)+A@(3*e*t**2/(d-t)**4)
        Kr=L+Q@x
        val=b+(L+Kr)@x/2+rem
        M=Kr[:,8:]+np.einsum('ik,kj->ij',F*(12*t**2/(d-t)**5)+A*(6*e*t/(d-t)**4),W)
        if np.max(val)>0.1:return None
        if np.all(val<r):
            a=np.linalg.solve(np.eye(15)-M,np.ones(15))
            if np.min(a)>0:return r,a
            return None
        r=val*1.0003+1e-13
    return None

def check(payload,e,a):
    c,n,b,L,Q,E,G=payload
    r,w=([outwardguess(float(x)) for x in row] for row in a)
    x=[e]*8+r
    assert all(v>unit/2**100 for v in r) and all(y>0 for y in w)
    # Positive mass-weighted torque of the omitted normal on the entire set.
    pos=[y+A(0,sum(abs(z)*t for z,t in zip(row,x)).abs_upper()) for y,row in zip(c,G.tolist())]
    assert sum((1+A(0,e))*(pos[2*i]*n[2*i+1]-pos[2*i+1]*n[2*i]) for i in range(8))>0
    rb=[A(0) for i in M];kb=rb[:]
    for d,s,V,F,H in E:
        v=[sum(c*h for c,h in zip(g,x)) for g in s]
        rho=outwardguess(max(map(float,v))*1.00000001)
        assert all(t<rho for t in v)
        sep=d-rho;assert sep>0
        ew=sum(z*wv for z,wv in zip(V,w))
        for i in M:
            rb[i]+=F[i]*4*rho**3/sep**5+H[i]*3*e*rho**2/sep**4
            kb[i]+=ew*(F[i]*12*rho**2/sep**5+H[i]*6*e*rho/sep**4)
    for i in M:
        db=[sum(a*y for a,y in zip(row,x)) for row in Q[i]]
        v=b[i]+sum((l+d/2)*t for l,d,t in zip(L[i],db,x))+rb[i]
        z=sum((L[i][8+j]+db[8+j])*w[j] for j in M)+kb[i]
        assert v<r[i] and z<w[i]
    return max(map(float,r))

if __name__=='__main__':
    data=roots(False)
    vals=[]
    for j in [14,9,2,4]+[k for k in range(1,21) if k not in (14,9,2,4)]:
        t0=time.monotonic()
        C=coefficients(data[j][0])
        for ppm in [3000,2200,1800,1500,1200,1000,900,800,700,600,500,400,350,300,250,200,175,150,125,100,75,50,25,10]:
            a=approx(C,ppm*1e-6)
            if a is None:continue
            r=check(C,unit*ppm/10**6,a);vals.append(ppm)
            print('shape',j,'ppm',ppm,'radius',r,'time',round(time.monotonic()-t0,2),flush=True)
            break
        else: raise ArithmeticError(j)
    print('PASS uniform independent mass radius in ppm',min(vals))
