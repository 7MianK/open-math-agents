from fractions import Fraction as Q
from itertools import product
from math import isqrt, gcd
from collections import Counter, defaultdict
from pathlib import Path
import json,re
from sympy import integer_nthroot,factorint
from fibres import ROOT,quotients

def root(n,k):
    if n<0:return None
    if k==2:
        u,v=isqrt(n.numerator),isqrt(n.denominator)
        if u*u==n.numerator and v*v==n.denominator:return Q(u,v)
    else:
        u,a=integer_nthroot(n.numerator,k);v,b=integer_nthroot(n.denominator,k)
        if a and b:return Q(int(u),int(v))
    return None

def decode(s):return json.loads(re.sub(r'(-?\d+/\d+)',r'"\1"',s))
def point(p):return tuple(map(Q,p)) if len(p)==2 else None

def add(p,q):
    if p is None:return q
    if q is None:return p
    x,y=p;u,v=q
    if x==u and y==-v:return None
    m=(3*x*x/(2*y)) if x==u else (v-y)/(u-x)
    z=m*m-x-u
    return z,m*(x-z)-y

def neg(p):return (p[0],-p[1]) if p else None
def multiples(p,n):
    ps=[None]
    for _ in range(n):ps.append(add(ps[-1],p))
    return ps

def get_torsion(T):
    pts=[None]
    for n,g in zip(T[1],T[2]):
        pts=[add(p,q) for p in pts for q in multiples(point(g),n-1)]
    assert len(set(pts))==T[0]
    return pts

def recover(pt,chart,a,b,c,scale):
    if not pt:return 'identity',[]
    d=Q(24*c,(a*b)**2)
    x,y=pt[0]*scale**2,abs(pt[1])*scale**3
    if x<=0 or y==0:return 'boundary',[]
    Z=root(x/d if chart==0 else 33/x,2)
    if not Z:return 'nonsquare',[]
    v=y/d if chart==0 else y*Z**3/33
    assert v*v==33+d*Z**6
    u=(v-15)/12
    if u<=2:return 'nonpositive_ratio',[]
    disc=root(u*u-4,2)
    if not disc:return 'quadratic_discriminant',[]
    r=(u+disc)/2
    out=[]
    for ratio in [r,1/r]:
        t=root(ratio*Q(b,a),6)
        if t:out.append([ratio.numerator,ratio.denominator])
    return ('recovered' if out else 'sixth_class'),out

def generate_points(r,T):
    tors=get_torsion(T)
    G=[point(x) for x in r[3]]
    raw=set(tors)
    for g in G:
        for p in multiples(g,12):
            for t in tors:raw.add(add(p,t))
    for i,g in enumerate(G):
        for h in G[:i]:
            for x in multiples(g,3)[1:]:
                for y in multiples(h,3)[1:]:
                    for z in [add(x,y),add(x,neg(y))]:
                        for t in tors:raw.add(add(z,t))
    return raw

def controls():
    count=0
    for A,B in [(2,1),(3,2),(5,3),(9,4),(64,5),(729,128),(5*2**6,7*3**6)]:
        Q4=6*(A**4+B**4)+15*A*B*(A*A+B*B)+20*A*A*B*B
        def strip(n):
            v=1
            for p,j in factorint(n).items():v*=int(p)**(int(j)//6)
            return n//v**6,v
        a,X=strip(A);b,Y=strip(B);c,Z=strip(Q4)
        D=Q(24*c,(a*b)**2);w=Q(Z,(X*Y)**2);v=12*(Q(A,B)+Q(B,A))+15
        for i,(model,s) in enumerate(quotients(a,b,c)):
            x,y=(D*w*w,D*v) if i==0 else (33/w**2,33*v/w**3)
            x/=s**2;y/=s**3
            assert y*y==x**3+model
            action,ans=recover((x,y),i,a,b,c,s)
            assert action=='recovered' and [A,B] in ans
            count+=1
    return count

def main():
    models={b:(r,t) for b,r,t in map(decode,(ROOT/'ranks.txt').read_text().splitlines())}
    assert len(models)==len((ROOT/'models.txt').read_text().splitlines())
    known={tuple(x['shape']):x['excluded'] for x in (json.loads(s) for s in (ROOT.parent/'two-linear/ratio-curves.jsonl').read_text().splitlines())}
    cases=json.loads((ROOT.parent/'two-linear/ratio-descent.json').read_text())['cases']
    outcomes=Counter();counts=Counter();certs=[];hits=[]
    pts={b:generate_points(r,T) for b,(r,T) in models.items()}
    for cs in cases:
        sh=cs['shape'];unclear=0;rows=[]
        for a,b,c,dead in cs['assignments']:
            if dead:continue
            rankcert=None
            for i,(m,s) in enumerate(quotients(a,b,c)):
                r,T=models[m]
                candidates=[]
                for pt in pts[m]:
                    result,ans=recover(pt,i,a,b,c,s)
                    counts[result]+=1
                    candidates+=ans
                if r[1]==0 and not candidates:rankcert=(i,m,T[0])
                for A,B in candidates:
                    lam=root(Q((A+B)**6-A**6-B**6,sum(t**6 for t in sh)),6)
                    if lam:
                        vec=[A*lam.denominator,B*lam.denominator]+[x*lam.numerator for x in sh]
                        F=(A+B)*lam.denominator
                        assert min(vec)>0 and sum(x**6 for x in vec)==F**6
                        hits.append([F,vec])
            if rankcert is None:unclear+=1
            rows.append([a,b,c,rankcert])
        old=known[tuple(sh)]
        outcomes[f'old_{old}_new_{unclear==0}']+=1
        certs.append(dict(shape=sh,old=old,all_new=not unclear,fibres=rows))
    (ROOT/'certificates.json').write_text(json.dumps(certs,separators=(',',':'))+'\n')
    print(json.dumps(dict(controls=controls(),curves=len(models),counts=counts,shapes=outcomes,hits=hits),indent=2))

if __name__=='__main__': main()
