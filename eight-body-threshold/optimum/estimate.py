"""Verified bounds for a projected section in nine variables."""
from model import *
def system(p,radii,start=None):
    c,m,f,L,H,C,ed,G,V,S0=p
    e=vmax(radii[:8])
    t=unit/2**42
    r=start if start is not None else [t]*14
    LV=absolute(L)
    for _ in range(9):
        z=radii+r
        err,var,E=basebounds(p,z,e)
        # Residual y - B F has derivative I minus the correction block.
        corr=Mat([[abs(L[i,j]-int(j==i+9))+var[i,j] for j in Y] for i in T])
        lip=[sum(row) for row in corr.tolist()]
        val=[abs(f[i])+sum(abs(L[i,j]-int(i+9==j))*z[j] for j in Z)+err[i] for i in T]
        if all(k<1 for k in lip) and all(y<rr for y,rr in zip(val,r)):break
        r=[upward(1.20*abs(float(y))+1e-12) for y in val]
        if max(map(float,r))>0.02:return None
    else:return None
    x=[a+symmetric(dot(vabs(row),z)) for a,row in zip(c,G.tolist())]
    assert dot(c0,x)>14 and dot(c0,[q*(m[k//2]+symmetric(e)) for k,q in enumerate(x)])>14
    J=(eye(14)-corr).inv()
    W=absolute(J)
    Yp=W*Mat([[LV[i,k]+var[i,k] for k in P] for i in T])
    gy=[LV[14,j]+var[14,j] for j in Y]
    g=f[14]+symmetric(dot(LV.tolist()[-1],z)+err[14])
    gf=[L[14,j]+symmetric(var[14,j]+sum(gy[i]*Yp[i,j] for i in T)) for j in P]
    us=[Yp[i,8] for i in T]
    R=[]
    for i in I:
        # Direction (ds=1, dy/ds in [-us,us]). H is signed at the center.
        h=H[i]
        ry=sum(us[k]*(2*abs(h[8,k+9])+sum(abs(h[k+9,l+9])*us[l] for l in T)) for k in T)
        rt=dot(vabs(C.tolist()[i]),z)
        re=sum(b2[i]*l[8]**2+bt[i]*(2*l[8]+dot(us,l[9:]))*dot(us,l[9:]) for l,_,_,_,b2,bt in E)
        R.append((ry,rt,re))
    Yss=vecdot(W,[abs(H[i][8,8])+sum(R[i]) for i in T])
    errs=list(R[-1])+[dot(gy,Yss)]
    gss=H[14][8,8]+symmetric(sum(errs))
    return dict(g=g,gs=gf[8],gm=gf[:8],gss=gss,r=r,y_s=us,y_ss=Yss,errs=errs,
                p=p,rad=radii,lip=vmax(lip),norm=(H[14][8,8],var[14,8],dot(gy,us)))
if __name__=='__main__':
    for s in ['0','.05','.06','.07','.08','.1176','.16','.18','.20','.28']:
        pl=coeff(contact(A(s)))
        for h in [0.0001,0.005]:
            r=system(pl,[A('.0031')]*8+[A(h)])
            if r is None:print('fail',s,h);continue
            print(s,h,'g',r['g'].str(4),'gs',r['gs'].str(4),'gss',r['gss'].str(4),'errors',[round(float(z),5) for z in r['errs']], 'central', [round(float(z),5) for z in r['norm']])
            if s=='.1176':print('gm',list(x.str(3) for x in r['gm']))
