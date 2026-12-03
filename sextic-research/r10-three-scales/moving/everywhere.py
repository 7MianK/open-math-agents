"""Certify local points with nonzero coordinates on every branch left by the free-gap tests."""
from functools import lru_cache
from collections import Counter
from math import gcd
import json
from sympy import factorint
from whole import ROOT,inputs,val
from fibres import primes,powers

def cube_ratio(a,b,p):
    if not a or not b:return False
    v=val(a,p);w=val(b,p)
    if (v-w)%3:return False
    if p==3:
        return a//p**v*pow(b//p**w,-1,9)%9 in (1,8)
    if p%3!=1:return True
    return pow(a//p**v*pow(b//p**w,-1,p)%p,(p-1)//3,p)==1

@lru_cache(maxsize=4096)
def pair_examples(p,k,c,d):
    m=p**k; powers={}
    for a in range(1,m+1):
        powers.setdefault((pow(a,6,m),bool(a%p)),a)
    choices={}
    for (u,du),x in powers.items():
        for (v,dv),y in powers.items():
            if du or dv:choices.setdefault((c*u+d*v)%m,(x,y))
    return choices

def small(p,k,c,d,t):
    if cube_ratio(2,t,p):return 'minus'
    m=p**k
    choices=pair_examples(p,k,c%m,d%m)
    for x,y in choices.values():
        if cube_ratio(c*x**6+d*y**6,2*t,p):return 'plus'
    for w in range(1,m+1):
        a=1-w**6
        if a%m not in choices or not cube_ratio(1-w**3,t,p):continue
        x,y=choices[a%m]
        # Keep w exactly fixed, lift one pair coordinate by strong Hensel.
        delta=a-c*x**6-d*y**6
        derivative=min(val(6*c*x**5,p),val(6*d*y**5,p))
        if delta==0 or val(delta,p)>2*derivative:return 'finite'
    return None

def tame(p,c,d,t):
    assert p>3 and c%p and d%p
    if pow(-d*pow(c,-1,p)%p,(p-1)//gcd(p-1,6),p)==1:return 'cancel'
    v=val(t,p)
    if v%3:return None
    t=t//p**v%p
    if cube_ratio(2,t,p):return 'minus'
    six=powers(p,6)
    for h in six:
        if cube_ratio((c+d*h)%p,2*t,p):return 'plus'
    if cube_ratio(d,2*t,p):return 'plus'
    # Nondegenerate affine charts following an initial residue point.
    targets={(c*x+d*y)%p for x in six for y in six if x or y}
    cubes=powers(p,3)
    if any((1-w*w)%p in targets and (1-w)%p and cube_ratio((1-w)%p,t,p) for w in cubes):
        return 'finite'
    if (-1)%p in targets and cube_ratio(-1,t,p):return 'finite'
    return None

def norm(c,cc,p):
    return c//p**(6*min(val(x,p) for x in cc))

def run():
    unresolved={tuple(r) for r in json.loads((ROOT/'whole-remaining.json').read_text())}; hist=Counter()
    records=[]
    for row in inputs():
        if tuple(row[:5]) not in unresolved:continue
        *_,cc,dd,c,d,t=row
        for p,k in ((2,5),(3,4),(7,2)):
            result=small(p,k,norm(c,cc,p),norm(d,dd,p),t)
            assert result,(row[:5],p)
            hist[(p,result)]+=1
        tested={p for p in primes(443) if p%12==7 and p!=7}
        tested.update(p for p,exp in factorint(abs(t)).items() if p>7 and p%4==3 and exp%3)
        for p in sorted(tested):
            result=tame(p,norm(c,cc,p),norm(d,dd,p),t)
            assert result,(row[:5],p)
            hist[('tame',result)]+=1
    print('everywhere locally soluble on all nonzero coordinates',len(unresolved))
    print(sorted((str(key),n) for key,n in hist.items()))
if __name__=='__main__':run()
