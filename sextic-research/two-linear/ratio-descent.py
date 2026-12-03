#!/usr/bin/env python3
"""Assign sixth-power-free factors of the linear pair and its complementary quartic."""
import functools
import itertools
import json
import math
from pathlib import Path
from sympy import factorint

MODULI=[(7,49),(3,81),(2,128),(13,13),(19,19),(31,31),(37,37),(43,43),(61,61),
        (73,73),(97,97),(103,103),(109,109),(127,127),(139,139),(151,151),(157,157),(163,163),
        (181,181),(193,193),(199,199),(211,211),(5,25),(11,121),(2,512),(3,243),(7,343),
        (13,169),(19,361),(31,961)]

def quartic(a,b):
    return 6*(a**4+b**4)+15*a*b*(a*a+b*b)+20*a*a*b*b

def assignments(sigma):
    fac=dict(factorint(sigma))
    choices=[(1,1,1)]
    for p in sorted(set(fac)|{2,3}):
        v=fac.get(p,0)%6
        if p==2:
            options={(p**i,1,p**((v-i)%6)) for i in range(6)}
            options|={(b,a,c) for a,b,c in options}
        elif p==3:
            s=p**((v-1)%6)
            options={(s,1,p),(1,s,p)}
        elif v:
            q=p**v
            options={(q,1,1),(1,q,1)}
            if p==11 or pow(33%p,(p-1)//2,p)==1:options.add((1,1,q))
        else:continue
        choices=[(a*x,b*y,c*z) for a,b,c in choices for x,y,z in options]
    return sorted({(min(a,b),max(a,b),c) for a,b,c in choices})


@functools.cache
def powers(m):
    return {pow(x,6,m) for x in range(m)}

@functools.cache
def permitted(p,m,a,b,c):
    pp=powers(m)
    aa={a*x%m for x in pp}
    bb={b*x%m for x in pp}
    cc={c*x%m for x in pp}
    for x,y in itertools.product(aa,bb):
        if x%p==y%p==0:continue
        if p in (2,3,7) and x%p and y%p:continue
        if quartic(x,y)%m in cc:return True
    return False

def examine(sigma):
    rows=assignments(sigma);out=[]
    for a,b,c in rows:
        for p,m in MODULI:
            if not permitted(p,m,a%m,b%m,c%m):
                reason=m;break
        else:reason=0
        out.append([a,b,c,reason])
    return out

def factor6(n):
    return math.prod(int(p)**(v%6) for p,v in factorint(n).items())

if __name__=='__main__':
    data=[]
    for shape in itertools.combinations_with_replacement(range(1,11),3):
        if math.gcd(*shape)!=1:continue
        s=sum(x**6 for x in shape)
        data.append(dict(shape=shape,assignments=examine(s)))
    controls=[]
    for f,a,b,n in json.loads(Path('five-million.json').read_text())['rows'][:4]:
        assert (a+b)**6-a**6-b**6==42**6*n==a*b*quartic(a,b)
        x,y=sorted([factor6(a),factor6(b)])
        z=factor6(quartic(a,b))
        assert [x,y,z,0] in examine(n)
        controls.append([a,b,x,y,z])
    print(json.dumps(dict(cases=data,controls=controls),separators=(',',':')))
