"""Independent rational group arithmetic, and controls for the exact PARI lift."""
import argparse
import json
import math
from fractions import Fraction as F
from pathlib import Path
from build import point
from catalogue import twist
from run import run
from mw_sieve import do

ROOT=Path(__file__).parent

def add(P,Q):
    if P is None:return Q
    if Q is None:return P
    x,y=P;u,v=Q
    if x==u and y==-v:return None
    m=3*x*x/(2*y) if P==Q else (v-y)/(u-x)
    a=m*m-x-u
    return a,m*(x-a)-y

def mult(P,n):
    q=None
    if n<0:P=(P[0],-P[1]);n=-n
    for _ in range(n):q=add(q,P)
    return q

def shape(d,P):
    u,v=P
    X=(36*d+v)/(6*u);Y=(36*d-v)/(6*u)
    c=math.lcm(X.denominator,Y.denominator)
    A,B=int(X*c),int(Y*c)
    assert A**3+B**3==d*c**3 and math.gcd(A,math.gcd(B,c))==1
    return (A,B,c)

def main(gp):
    jobs=json.loads((ROOT/'jobs.json').read_text())
    d,s=twist(F(5**3+44**3));P=point(d,F(5)/s,F(44)/s)
    l=s/117
    j=dict(tag='control',name='denominator-5',d=d,points=[P],box=[1],tors=[],scales=[[l.numerator,l.denominator]])
    controls=[]
    for scale in (1,2):
        r=run([j],[(164634914,scale)],gp)[0]
        assert r['hits']
        i,coef,ti,li,A,B,C,h=r['hits'][0]
        vals=[F(k*scale,h) for k in (A,B,C)]
        assert vals==[F(k*scale,5) for k in (5,44,117)]
        n=164634914*scale**6;assert sum(x**6 for x in vals)==n
        controls.append(dict(target=n,seeds_sixth_content=scale,slope=[l.numerator,l.denominator],rational_coords=list(map(str,vals)),hit=r['hits'][0]))
    j=next(j.copy() for j in jobs if j['name']=='9747f2')
    d=j['d'];P,Q=(tuple(F(*coord) for coord in R) for R in j['points'])
    xy=[]
    for a in (1,2,3):
        for b in (-3,-2,-1,1,2,3):
            shp=shape(d,add(mult(P,a),mult(Q,b)));A,B,C=shp
            if min(A,B)>0 and max(A,B)//math.gcd(A,B)>300:xy.append((max(A,B),a,b,shp))
    _,a,b,(A,B,C)=min(xy)
    N=A**6+B**6+C**6
    j.update(box=[a,abs(b)],scales=[[1,1]])
    r=run([j],[(N,1)],gp)[0]
    h=next(x for x in r['hits'] if x[1]==[a,b])
    assert h[-4:]==[A,B,C,1]
    j1=next(j.copy() for j in jobs if j['tag']=='catalogue' and j['rank']==1)
    d=j1['d'];P=tuple(F(*x) for x in j1['points'][0])
    for k in range(1,32):
        As=shape(d,mult(P,k))
        if min(As)>0 and max(As[:2])//math.gcd(*As[:2])>300:break
    else:raise AssertionError
    RM=sum(x**6 for x in As);j1['scales']=[[1,1]]
    mw=do([j1],[RM],5040,1500)
    assert mw['curves'][0]['scales'][0]['surviving_mask']=='0x1'
    controls.append(dict(target=N,description='rank-two mixed generator',coefficients=[a,b],shape=[A,B,C],hit=h))
    controls.append(dict(target=RM,description='unbounded rank-one sieve positive control',multiple=k,d=d,shape=list(As)))
    print(json.dumps(controls,indent=2))
    (ROOT/'controls.json').write_text(json.dumps(controls,indent=2)+'\n')
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--gp',default='gp');main(a.parse_args().gp)
