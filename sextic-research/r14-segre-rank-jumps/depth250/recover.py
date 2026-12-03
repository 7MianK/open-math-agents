from fractions import Fraction as Q
from math import isqrt
from itertools import product
from functools import cache
from sympy import integer_nthroot,primerange
from seeds import ROOT
import json
def point(v):return tuple(Q(*t) for t in v)
def vec(P):return [[x.numerator,x.denominator] for x in P] if P else []
def add(P,R):
    if P is None:return R
    if R is None:return P
    x,y=P;z,w=R
    if x==z:
        if y==-w:return None
        m=3*x*x/(2*y)
    else:m=(w-y)/(z-x)
    h=m*m-x-z;return h,m*(x-h)-y
def mul(n,P):
    if n<0:return mul(-n,(P[0],-P[1]))
    Q0=None
    while n:
        if n%2:Q0=add(Q0,P)
        P=add(P,P);n//=2
    return Q0
def root(q,e):
    if q<0 and e%2==0:return None
    a,ok=integer_nthroot(abs(q.numerator),e)
    if not ok:return None
    b,ok=integer_nthroot(q.denominator,e)
    return Q(a if q>=0 else -a,b) if ok else None
def local3_square(x):
    if not x:return False
    n,d=x.numerator,x.denominator;e=0
    while n%3==0:n//=3;e+=1
    while d%3==0:d//=3;e-=1
    return e%2==0 and (n*d)%3==1
def original(row,U,W):
    k,a,b,f,s,t,d,_=row
    return (4*k*d*W/(f*f*U)**2, 4*k*(t+s*W**3)/(f*f*U)**3)
def inverse(row,P):
    if P is None:return None
    k,a,b,f,s,t,d,_=row;x,y=P
    if not x or y==-4*k:return None
    w=root(Q(t*(y-4*k),s*(y+4*k)),3)
    if not w:return None
    u=root(t-s*w**3,3)
    if not u:return None
    U=u/f**2
    assert original(row,U,w)==P and f**6*U**3+s*w**3==t
    return U,w
def isog(row,P):
    x,y=P;k=row[0];B=16*k*k
    R=((x**3+4*B)/x**2,y*(x**3-8*B)/x**3)
    assert R[1]**2==R[0]**3-432*k*k
    return R
def independent(row,P,R):
    k=row[0];B=16*k*k;assert not integer_nthroot(B,3)[1]
    seen=set();proof=[]
    for p in primerange(5,500):
        if k%p==0 or any(g.denominator%p==0 for pt in (P,R) for g in pt):continue
        for t in range(p):
            if (t**3+B)%p:continue
            chars=[]
            for x,y in (P,R):
                xx=x.numerator*pow(x.denominator,-1,p)%p
                b=(xx-t)%p or 3*t*t%p
                chars.append(int(pow(b,(p-1)//2,p)!=1))
            c=tuple(chars)
            if any(c) and c not in seen:seen.add(c);proof.append([int(p),t,chars])
            if len(seen)>=2:return proof
    return None
def test(row,found):
    k,a,b,f,s,t,d,_=row
    O=original(row,Q(1),Q(-1))
    C=[point(p) for p in found[3]]
    choice=next(((pt,pr) for pt in C if (pr:=independent(row,O,pt))),None)
    if choice is None:return None
    P,cert=choice
    hits=[];real=[];local=[];both=[];ct=0
    # Every translate O+3R has the correct diagonal-cubic Kummer class.
    # Other residue classes of the Mordell group can also lift.
    for i,j in product(range(-5,6),repeat=2):
        if j==0:continue
        Z=add(mul(i,O),mul(j,P))
        u=inverse(row,Z)
        if u is None:continue
        ct+=1
        U,W=u; positive=min(u)>0;sq3=all(local3_square(t) for t in u)
        val=[i,j,vec(u)]
        if positive:real.append(val)
        if sq3:local.append(val)
        if positive and sq3:both.append(val)
        if positive and root(U,2) and root(W,2):
            v=root(U,2);w=root(W,2);bs=[Q(a),Q(b),f*v,a*w,b*w]
            assert sum(x**6 for x in bs)==f**6;hits.append([vec(bs),f])
    return dict(seed=[a,b,f],k=k,marked=vec(O),additional=vec(P),weierstrass_minus=[vec(isog(row,x)) for x in [O,P]],independence=cert,lifts=ct,positive=len(real),local3=len(local),positive_local3=len(both),sample=min(both or local or real,key=lambda z:sum(len(str(x)) for v in z[-1] for x in v),default=None),hits=hits)
def main():
    rows=[json.loads(l) for l in (ROOT/'ranks.jsonl').read_text().splitlines()]
    out=[]
    for row,found in rows:
        if found and len(found[3])>=2:
            r=test(row,found)
            if r:out.append(r);print(r['seed'],r['k'],r['positive_local3'],flush=True)
    (ROOT/'jump-certificates.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
if __name__=='__main__':main()
