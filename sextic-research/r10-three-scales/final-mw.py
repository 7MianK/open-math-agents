"""Certify the finite-group calculations on the final three cubic-gap fibres."""
from itertools import product
from math import gcd
from fractions import Fraction
import json
from mw import Curve, ROOT

CASES={196:(-621479580886602828,(4462237,9393008885),6,2,5,(139,)),
       510:(-17649065337484105861803,(26846643,41236443648),6,3,5,(7,37))}

def image(E,q):
    return {E.mul(q,A) for A in E.points}

def possible(E,m,point,c,d,t,scale):
    multiples=image(E,m)
    good={Q for Q in E.points if E.local(Q,c,d,t,scale)}
    return [i for i in range(m) if any(E.add(E.mul(i,point),h) in good for h in multiples)]

def polynomial(coeffs,n,p):
    a=0
    for c in reversed(coeffs):a=(a*n+c)%p
    return a

def cover_point(E,cv):
    p=E.q
    for u in range(p):
        ysq=polynomial(cv[0],u,p)
        for v in range(1,p):
            if v*v%p!=ysq:continue
            point=(polynomial(cv[1],u,p)*pow(v,-2,p)%p,
                   polynomial(cv[2],u,p)*pow(v,-3,p)%p)
            assert point in E.points
            return point
    raise RuntimeError('no finite test point on cover')

def check():
    rows={r[0]:r for r in json.loads((ROOT/'open-bad.json').read_text())}
    assert set(rows)=={196,304,510}
    for i,(b,gen,scale,m,proof,qs) in CASES.items():
        r=rows[i];c,d,t=r[-3:]
        assert -432*t*t==b*scale**6 and gen[1]**2==gen[0]**3+b
        E=Curve(proof,b); generator=tuple(x%proof for x in gen)
        assert generator not in image(E,m)
        active=set(range(m))
        for q in qs:
            E=Curve(q,b)
            choices=possible(E,m,tuple(x%q for x in gen),c,d,t,scale)
            print(i,q,'permitted',choices)
            active.intersection_update(choices)
        assert not active
    i=304;c,d,t=rows[i][-3:];b=-19735210565220492;scale=42
    assert -432*t*t==b*scale**6
    covers=[json.loads(line) for line in (ROOT/'covers.jsonl').read_text().splitlines()]
    assert len(covers)==2
    active=set(product(range(2),repeat=2))
    for q in (31,877):
        E=Curve(q,b)
        points=[cover_point(E,cv) for cv in covers]
        good={Q for Q in E.points if E.local(Q,c,d,t,scale)}
        shifts=image(E,2)
        choices=set()
        for i,j in product(range(2),repeat=2):
            z=E.add(points[0] if i else None,points[1] if j else None)
            if any(E.add(z,h) in good for h in shifts):choices.add((i,j))
        print(304,q,'cover points',points,'allowed classes',sorted(choices))
        active.intersection_update(choices)
    assert not active

if __name__=='__main__':check()
