"""Verify the connection between continuations 9 and 14 and isolate their fold."""
import tubes as T
from tubes import *

def main(data=None):
    T.PIV=7;T.HEAVY=1
    if data is None:data=roots(False)
    left=lift(data,9,LIFT);right=lift(data,14,list(range(8)))
    a0=-unit*1240/1024;b0=-unit*1108/1024
    assert a0<left[7]<right[7]<b0
    p,pa,d0=endpoint(left,a0)
    assert pa[-1]<0 and d0>0
    logs=[];links=[(left,[]),(right,[])]
    for j in range(33):
        a=a0+unit*j/256
        p,pa=walk(p,pa,a,a+unit/256,logs,links)
    assert all(len(marker)==1 for x,marker in links)
    assert pa[-1]<0 and logs[-1][-2]<0
    assert logs[0][0]==a0 and logs[-1][1]==b0
    assert all(r[1]==t[0] for r,t in zip(logs,logs[1:]))
    assert all(r[0]<r[1] for r in logs)
    j=next(i for i,row in enumerate(logs) if row[-2]<0)
    assert all(row[-2]>0 for row in logs[:j]) and all(row[-2]<0 for row in logs[j:])
    assert all(row[2] in ('+','C') for row in logs[:j]) and all(row[2] in ('-','C') for row in logs[j+1:])
    assert logs[j][2]=='C'
    a,b,_,curv,c,u,r,*_=logs[j];m=(a+b)/2
    assert left[7]<a<b<right[7]
    print('linked cells',len(logs),'concavity tests',sum(row[2]=='C' for row in logs))
    print('turning cell',a,b,'strict upper bound on second derivative',curv.upper().str(8))
    print('equal endpoints',left[7].str(15),right[7].str(15))
    for _ in range(60):
        t=(a+b)/2
        guess=predict(c,u,t-m)
        _,v,d=endpoint(guess,t)
        assert inside(v,guess,r)
        if d>0:a=t
        else:
            assert d<0
            b=t
    t=(a+b)/2
    h=(b-a)/2
    w=t+A(0,h)
    v=refine(predict(c,u,t-m),t,6)
    f,D=H(v,w);B=midpoint(D.inv())
    rad=8*h
    Z=box(v,rad)
    J=H(Z,w)[1]
    assert regular(B,J,[abs(k) for k in (B*f).entries()],rad)
    assert inside(Z,predict(c,u,w-m),r)
    vel=J.solve(e16)
    d2=-J.solve(second(Z,vel.entries()))[15,0]
    assert d2<0
    print('s*',w)
    print('mu*',Z[-1])
    print('second derivative at fold',d2)
    assert A('0.012076712787481164305')<Z[-1]<A('0.012076712787481164307')
    q=full(Z)
    disc=[]
    for i in range(8):
        if i==1:continue
        x,y=dx(q,i,1);sq=x*x+y*y
        assert all(not sq.overlaps(d) for d in disc)
        disc.append(sq)
    assert any(abs(y)>unit/10 for y in q[1::2])
    print("No stabilizer at turn. Squared distances from the distinguished body:")
    print(' '.join(d.str(12) for d in disc))
    def record(z):
        return [float(x) for x in [z[7],z[-1]]+full(z)]
    if "--link" in sys.argv:
        pr=ctx.prec
        from distance import bridge
        bridge(Z,vel.entries(),pr)
    # Rounded guide data for figures only.
    info={'equal9':record(left),'equal14':record(right),'turn':record(Z),
          'guide':[record(row[-1]) for row in logs]}
    Path(__file__).with_name('guide.json').write_text(json.dumps(info,separators=(',',':')))
    Path(__file__).with_name('slabs.tsv').write_text('s_left\ts_right\ttest\tmass_minus_one_right\tderivative_right\n'+''.join(
        f'{float(a):.16g}\t{float(b):.16g}\t{sign}\t{float(mu):.14g}\t{float(der):.14g}\n' for a,b,sign,_,_,_,_,mu,der,_ in logs))
    print('PASS: branches 9 and 14 meet at an ordinary fold when body 1 is heavier.')
if __name__=='__main__':main()
