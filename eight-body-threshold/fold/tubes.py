"""A rigorously continued fold for the eight-body problem with a single heavy body.
Only numerical seeds use binary64. All decisions use outward-rounded real balls.
"""
import sys, json, math, time
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'nearby'))
from branches import A,Mat,ctx,edges,keep,col,dx,absum,midpoint,roots,unit
ctx.prec=180
if not __debug__: raise RuntimeError
dim=range(16)
PIV=15
HEAVY=1
I=Mat([[int(i==j) for i in dim] for j in dim])
LIFT=[0,7,5,6,2,1,3,4]
e16=col(int(i==15) for i in dim)
def full(z):
    return z[:1]+[A(0)]+z[1:-1]
def add(a,b):return [x+y for x,y in zip(a,b)]
def center(v):return [x.mid() for x in v]
def inside(x,c,r):return all(abs(a-b)<r for a,b in zip(x,c))
def H(z,t):
    """Physical weighted center at origin. Uses m_j on row i. Last equation z[PIV]=t."""
    x=full(z);m=[unit]*8;m[HEAVY]=1+z[-1]
    assert m[HEAVY]>0 and x[0]>1
    F=list(x)
    J=[[A(int(k==l)) for l in dim]+[A(0)] for k in dim]
    for i,j in edges:
        a,b=dx(x,i,j);s=a*a+b*b
        assert s>0
        v=1/(s*s.sqrt())
        h=3*v/s
        for k,w in enumerate([a*v,b*v]):
            F[2*i+k]-=m[j]*w;F[2*j+k]+=m[i]*w
            if j==HEAVY:J[2*i+k][-1]-=w
            if i==HEAVY:J[2*j+k][-1]+=w
        for l,k,w in [(0,0,v-a*a*h),(0,1,-a*b*h),(1,0,-a*b*h),(1,1,v-b*b*h)]:
            r,y=2*i+l,2*j+l
            J[r][2*i+k]-=m[j]*w;J[r][2*j+k]+=m[j]*w
            J[y][2*i+k]+=m[i]*w;J[y][2*j+k]-=m[i]*w
    return col([F[k] for k in keep]+[z[PIV]-t]),Mat([[J[k][l] for l in keep+[16]] for k in keep]+[[int(l==PIV) for l in dim]])

def second(z,b):
    """Second derivative of H in direction b. The last equation is affine."""
    x=full(z);u=full(b)
    m=[unit]*8;m[HEAVY]+=z[-1]
    dm=[A(0)]*8;dm[HEAVY]=b[-1]
    f=[A(0)]*16
    for i,j in edges:
        a,d=dx(x,i,j);v,w=dx(u,i,j)
        s=a*a+d*d;assert s>0
        r3=1/(s*s.sqrt())
        p=(a*v+d*w)/s
        t=15*p*p-3*(v*v+w*w)/s
        for k,(xx,uu) in enumerate([(a,v),(d,w)]):
            g1=(uu-3*xx*p)*r3
            g2=(t*xx-6*p*uu)*r3
            f[2*i+k]-=m[j]*g2+2*dm[j]*g1
            f[2*j+k]+=m[i]*g2+2*dm[i]*g1
    return col([f[k] for k in keep]+[A(0)])
def refine(seed,t,n=4):
    c=center(seed)
    for _ in range(n):
        f,j=H(c,t)
        c=center((col(c)-j.solve(f)).entries())
    return c
def box(c,r):return [x+A(0,r) for x in c]
def predict(c,u,s):return [x+y*s for x,y in zip(c,u)]
def regular(B,J,defect,r):
    # Every enclosure must be strictly contractive, with a strict self-map.
    return all(norm<1 and err+r*norm<r for norm,err in
        zip((absum(row) for row in (I-B*J).tolist()),defect))
def endpoint(seed,t):
    c=refine(seed,t,5)
    radius=unit/2**95
    f,j=H(c,t)
    B=midpoint(j.inv());Z=box(c,radius)
    J=H(Z,t)[1]
    assert regular(B,J,[abs(v) for v in (B*f).entries()],radius)
    return c,Z,J.solve(e16)[15,0] if PIV!=15 else unit
def tube(c,t,h):
    # H(c+u*s,t+s), Taylor expansion in s. Enclose s in [-h,h].
    f,j=H(c,t)
    B=midpoint(j.inv())
    u=center((B*e16).entries())
    base=predict(c,u,A(0,h))
    err=[abs(x)+abs(y)*h+abs(w)*h*h/2 for x,y,w in zip(
          (B*f).entries(),(B*(j*col(u)-e16)).entries(),(B*second(base,u)).entries())]
    # A rounded proposal is always checked by strict comparisons below.
    r=A(1+math.ceil(max(map(float,err))*2**62))/2**61
    if not r<unit/16:return
    Z=box(base,r)
    J=H(Z,t+A(0,h))[1]
    if not regular(B,J,err,r):return
    return u,r,Z,J,B
def slope(Z,J,B):
    # Use the preconditioned interval systems for the first and second derivatives.
    D=B*J
    v=D.solve(B*e16)
    a=v[15,0]
    if a>0:return '+',a
    if a<0:return '-',a
    b=-(D.solve(B*second(Z,v.entries())))[15,0]
    if b<0:return 'C',b
    return '?',b

def walk(p,pa,a,b,logs,links,depth=0):
    assert depth<27
    t=(a+b)/2;h=(b-a)/2
    mid=refine(p,t)
    ans=tube(mid,t,abs(h))
    if ans:
        u,r,Z,J,B=ans
        l,rgt=predict(mid,u,-h),predict(mid,u,h)
        if inside(pa,l,r):
            sign,val='M',unit
            if PIV!=15:
                try:sign,val=slope(Z,J,B)
                except ZeroDivisionError:sign='?'
            if sign!='?':
                v,va,dv=endpoint(rgt,b)
                if inside(va,rgt,r):
                    for x,marker in links:
                        if a<x[PIV]<b:
                            assert inside(x,predict(mid,u,x[PIV]-t),r)
                            marker.append((a,b))
                    logs.append((a,b,sign,val,mid,u,r,va[-1],dv,v))
                    return v,va
    q,qa=walk(p,pa,a,t,logs,links,depth+1)
    return walk(q,qa,t,b,logs,links,depth+1)

def lift(data,i,p):
    return [data[i][0][2*p[k//2]+k%2] for k in keep]+[A(0)]

def family(data,i,k,direction):
    global PIV,HEAVY
    PIV=15;HEAVY=k
    pa=lift(data,i,list(range(8)));p=center(pa)
    logs=[]
    t=unit*direction*13/1000
    # Exact rational endpoints are enclosed in balls. Use dyadic endpoints
    # instead, chosen past 13/1000.
    t=unit*direction*107/8192
    assert t*direction>unit*13/1000
    for j in range(4):
        p,pa=walk(p,pa,j*t/4,(j+1)*t/4,logs,[])
    assert logs[0][0]==0 and logs[-1][1]==t
    assert all(row[1]==nxt[0] for row,nxt in zip(logs,logs[1:]))
    assert all((row[1]-row[0])*direction>0 for row in logs)
    return len(logs)

def allpaths(data=None):
    if data is None:data=roots(False)
    reps=[(i,j) for i,(_,g) in sorted(data.items()) for j in range(8)
          if j==min(a[j] for a in g)]
    assert len(reps)==85
    pause={(9,7),(14,1)}
    assert pause.issubset(set(reps))
    start=time.monotonic();count=0
    for s in [1,-1]:
        result=[]
        for i,j in reps:
            if s==1 and (i,j) in pause:continue
            n=family(data,i,j,s)
            count+=n;result.append((i,j))
            print('path',s,i,j,n,round(time.monotonic()-start,2),flush=True)
        assert set(result)==set(reps)-(pause if s==1 else set())
        print('PASS',len(result),'paths to',s*107,'/8192',flush=True)
    print('total slabs',count)

if __name__=='__main__':allpaths()
