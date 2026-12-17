"""Matrix version of boxes.py for higher radii. See MODAL.md.
Integer endpoints use atomic units of 2^-16 ppm.
"""
from modal import *
from pathlib import Path
from itertools import product
tick=unit/(10**6*2**16)
def rot(x):return [z for j in range(8) for z in [-x[2*j+1],x[2*j]]]
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def field(c,m):
    H=matrix(lambda i,j:int(i==j),16,16)
    f=c[:];L=Mat(16,8)
    for i,j in edges:
        a,b=dx(c,i,j);v=norm2(a,b);k=1/v**3
        assert v>0
        for u,z in enumerate((a,b)):
            f[2*i+u]-=m[j]*k*z;f[2*j+u]+=m[i]*k*z
            L[2*i+u,j]+=k*z;L[2*j+u,i]-=k*z
            for h,y in enumerate((a,b)):
                g=k*(int(u==h)-3*z*y/v**2)
                for l,o in ((i,j),(j,i)):
                    H[2*l+u,2*l+h]-=m[o]*g;H[2*l+u,2*o+h]+=m[o]*g
    return H,f,L

def contact(c,m,n):
    # Exact slice n^T x = 0, torque recovers the omitted equation.
    def eq(y):
        H,f,_=field(y,m)
        for j in P:H[1,j]=n[j]
        f[1]=dot(n,y)
        return H,col(f)
    x=[v.mid() for v in c]
    for _ in range(8):
        H,f=eq(x)
        x=[v.mid() for v in (col(x)-H.solve(f)).entries()]
    H,f=eq(x)
    inv=midpoint(H.inv());radius=unit/2**97
    X=[y+A(0,radius) for y in x]
    assert X[0]>1
    J=eq(X)[0]
    Q=matrix(lambda i,j:int(i==j),16,16)-inv*J
    assert all(absum(row)*radius+abs(w)<radius for row,w in zip(Q.tolist(),(inv*f).entries()))
    return X

def gauge(c,n,m):
    H,f,L=field(c,m)
    # Orthonormal basis of the approximate slice, then exact projection.
    t=np.array(list(map(float,n)))
    V=np.linalg.qr(t.reshape(16,1),mode='complete')[0][:,1:]
    h=arr(H.tolist())*np.repeat(list(map(float,m)),2)[:,None]
    T=np.einsum('ij,ik,kl->jl',V,h,V)
    _,U=np.linalg.eigh(T)
    V=Mat(np.einsum('ij,jk->ik',V,U).tolist())
    nv=Mat([n])
    V=V-nv.transpose()*(nv*V)*(1/(nv*nv.transpose())[0,0])
    R=matrix(lambda i,j:V[j,i]*m[j//2],15,16)
    B=(R*H*V).inv()*R
    S0=midpoint(B*L)
    W=V*S0
    A1=matrix(lambda i,j: W[i,j] if j<8 else V[i,j-8],16,23)
    I=matrix(lambda i,j:int(j==i),15,15)
    T=I-B*H*V
    P0=B*L-S0+T*S0
    lin=matrix(lambda i,j:abs(P0[i,j] if j<8 else T[i,j-8]),15,23)
    return V,B,[abs(x) for x in (B*col(f)).entries()],lin,A1,S0

def coefficients(c,n,mass):
    V,B,constant,lin,G,S0=gauge(c,n,mass)
    A2=[Mat(23,23) for _ in P]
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
        # Assemble the outer products in 23 by 23 blocks. The two mass selectors
        # are coordinate vectors for delta_i and delta_j, respectively.
        xx,yy,ll=map(col,(X,Y,L))
        shape=ll*ll.transpose()*15-(xx*xx.transpose()+yy*yy.transpose())*(3/d**2)
        ei=col(int(z==i) for z in D)
        ej=col(int(z==j) for z in D)
        for m,Rm,Q in [(0,a,xx),(1,b,yy)]:
            cross=Q*ll.transpose()
            g=(shape*Rm-(cross+cross.transpose())*3)*k
            dg=(Q-ll*(3*Rm))*k
            hi=ei*dg.transpose()
            hj=ej*dg.transpose()
            A2[2*i+m]+=g*mass[j]+hj+hj.transpose()
            A2[2*j+m]-=g*mass[i]+hi+hi.transpose()
        # Directional supports of the planar edge-displacement zonotope.
        supp=[[abs(x*s+y*t) for x,y in zip(X,Y)] for s,t in dirs]
        W=[norm2(X[l+8],Y[l+8]) for l in M]
        E.append((d,supp,W,[norm2(*(mass[j]*row[2*i+k]-mass[i]*row[2*j+k] for k in range(2))) for row in rb],
                  [norm2(*vec(row,i))+norm2(*vec(row,j)) for row in rb]))
    H2=B*Mat([a.entries() for a in A2])
    Q=[[[abs(H2[l,23*u+v]) for v in D] for u in D] for l in M]
    return (c,[t/mass[k//2] for k,t in enumerate(n)],constant,lin.tolist(),Q,E,G),V,S0

def approx(payload,radii):
    e=max(radii)
    c,n,b,L,Q,E,G=payload
    d,s,W,F,A=zip(*E)
    b=np.array(list(map(float,b)));L=arr(L);d=np.array(list(map(float,d)))
    Q=np.array([arr(r) for r in Q]);s=np.array([arr(z) for z in s]);F=arr(F).T;A=arr(A).T;W=arr(W)
    r=np.zeros(15)
    for it in range(200):
        x=np.r_[np.array(radii),r]
        t=(s@x).max(axis=1)
        if np.min(d-t)<0.3:return None
        rem=F@(4*t**3/(d-t)**5)+A@(3*e*t**2/(d-t)**4)
        Kr=L+Q@x
        val=b+(L+Kr)@x/2+rem
        M=Kr[:,8:]+np.einsum('ik,kj->ij',F*(12*t**2/(d-t)**5)+A*(6*e*t/(d-t)**4),W)
        if np.max(val)>0.1:return None
        if np.all(val*1.00001<r):
            a=np.linalg.solve(np.eye(15)-M,np.ones(15))
            if np.min(a)>0:return r,a
            return None
        r=val*1.0003+1e-13
    return None

def check(payload,radii,a,mass):
    e=outwardguess(max(map(float,radii))*1.00000001);assert all(z<e for z in radii)
    c,n,b,L,Q,E,G=payload
    r,w=([outwardguess(float(x)) for x in row] for row in a)
    x=radii+r
    assert all(v>unit/2**100 for v in r) and all(y>0 for y in w)
    # Positive mass-weighted torque of the omitted normal on the entire set.
    pos=[y+A(0,sum(abs(z)*t for z,t in zip(row,x)).abs_upper()) for y,row in zip(c,G.tolist())]
    assert sum((mass[i]+A(0,e))*(pos[2*i]*n[2*i+1]-pos[2*i+1]*n[2*i]) for i in range(8))>0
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
        if not (v<r[i] and z<w[i]):return None
    return r

def certify(data,idx,ppm,cap):
    q=data[idx][0];n=rot([z.mid() for z in q])
    a=dot(n,q);b=dot(n,rot(q))
    assert b>1
    init=[(b*u-a*v)/norm2(a,b) for u,v in zip(q,rot(q))]
    zero=(0,)*8;half=(ppm*65536,)*8
    t0=time.monotonic();stats=[0,0,0,0];volume=[0]
    def rec(o,h,contacts,seed,depth):
        stats[0]+=1
        if stats[0]>cap: raise RuntimeError('subdivision cap')
        if stats[0]%100==0:print('progress',idx,ppm,stats,round(time.monotonic()-t0,2),'volume',float(volume[0]/math.prod(half)),flush=True)
        m=[1+t*tick for t in o]
        X=contact(seed,m,n) if depth else init
        rad=[t*tick for t in h]
        payload,V,S0=coefficients(X,n,m)
        hint=approx(payload,list(map(float,rad)))
        r=None if hint is None else check(payload,rad,hint,m)
        if r is not None:
            VI=(V.transpose()*V).inv()*V.transpose()
            for old,x in contacts:
                assert all(abs(k-i)<=u for k,i,u in zip(old,o,h))
                w=VI*col(t-u for t,u in zip(x,X))-S0*col((k-i)*tick for k,i in zip(old,o))
                assert all(abs(z)<y for z,y in zip(w.entries(),r))
            volume[0]+=math.prod(h)
            stats[1]+=1;stats[2]=max(stats[2],depth);stats[3]+=len(contacts)
            return
        # Split on the mass parameter estimated to move the softest mode most.
        G=payload[-1]
        axis=max(range(8),key=lambda j:h[j]*(0.2+abs(float(S0[0,j]))+0.1*sum(abs(float(G[k,j])) for k in P)))
        assert h[axis]%2==0 and h[axis]>1
        h2=list(h);h2[axis]//=2
        for sign in (-1,1):
            o2=list(o);o2[axis]+=sign*h2[axis]
            used=[(o,X)]+[(k,v) for k,v in contacts if (k[axis]<=o[axis])==(sign==-1)]
            rec(tuple(o2),tuple(h2),used,X,depth+1)
    rec(zero,half,[(zero,init)],init,0)
    assert volume[0]==math.prod(half)
    assert stats[0]==2*stats[1]-1==stats[3]
    print('PASS',idx,ppm,'ppm, nodes leaves depth contacts',stats,round(time.monotonic()-t0,2),'volume',float(volume[0]/math.prod(half)),flush=True)
if __name__=='__main__':
    data=roots(False)
    ppm=int(sys.argv[1])
    assert 1<=ppm<=3000
    targets=list(map(int,sys.argv[2:])) or [14,9]+[i for i in range(1,21) if i not in (14,9)]
    for idx in targets:certify(data,idx,ppm,130001)
    if sorted(targets)==list(range(1,21)):print('PASS uniform',ppm,'ppm')
