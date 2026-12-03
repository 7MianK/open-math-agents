"""Combine the two coprime rational factors in u^6+v^6."""
import argparse,json
from collections import Counter
from functools import lru_cache
from itertools import product
from pathlib import Path
from sympy import sqrt_mod
from descent import ROOT
@lru_cache(maxsize=None)
def pre(p,e):
    m=p**e
    sixth={pow(i,6,m) for i in range(m)}
    # The primitive pair may be written (zu,z) or (z,zu) with z a unit.
    # The only relevant scale is z modulo cubes because the two degree
    # weights are 2 and 4 in equations up to sixth powers.
    reps=[];used=set()
    cubes={pow(i,3,m) for i in range(1,m) if i%p}
    for z in range(1,m):
        if z%p and z not in used:
            reps.append(z);used.update(z*x%m for x in cubes)
    dirs={(z*z*(u*u+1)%m,z**4*(u**4-u*u+1)%m) for u in range(m) for z in reps}
    return sixth,dirs
@lru_cache(maxsize=150000)
def chart(p,e,a,b):
    m=p**e;h,dirs=pre(p,e)
    left={v*a%m for v in h};right={v*b%m for v in h}
    return any(u in left and v in right for u,v in dirs)
@lru_cache(maxsize=None)
def phi(p):
    s=int(sqrt_mod(-3,p));return ((3+s)*pow(2,-1,p))%p
def allocations(fac):
    branches=[(1,1)]
    for p,e in fac:
        q=p**e
        opts=(0,1) if p%12==1 else (0,)
        branches=[(a*q,b) if i==0 else (a,b*q) for a,b in branches for i in opts]
    return branches
def tryrow(a,b,fac,allow_equal):
    from math import isqrt
    if isqrt(b)**2==b and not allow_equal:return ['quartic-square']
    for p,e in fac:
        if p==2:continue
        if a%p==0:
            if pow(3*b%p,(p-1)//2,p)!=1:return ['left',p]
        elif pow(phi(p)*a%p,(p-1)//2,p)!=1:return ['right',p]
    for p,e in [(2,4),(3,3),(7,1),(13,1),(19,1),(31,1),(37,1),(43,1),(61,1),(67,1),(73,1),(79,1),(97,1),(103,1),(109,1),(127,1),(151,1),(157,1),(3,6),(7,3),(13,2)]:
        if not chart(p,e,a%(p**e),b%(p**e)):return ['chart',p,e]
    return None
def main(label):
    counts=Counter();live=[]
    with (ROOT/f'factor-split-{label}.jsonl').open('w') as stream:
        for line in (ROOT/f'descent-{label}.jsonl').open():
            d=json.loads(line)
            if not any(r is None for a,b,r in d.get('classes',[])):continue
            fac=[(p,e%6) for p,e in d['fac'] if e%6]
            f,*_,n=d['target']
            # A nonzero equal pair requires the sixth-free class of 2.
            R=1
            for p,e in fac:R*=p**e
            ds=[(a,b,tryrow(a,b,fac,R==2)) for a,b in allocations(fac)]
            stream.write(json.dumps([d['target'],ds],separators=(',',':'))+'\n')
            remain=[(a,b) for a,b,r in ds if r is None]
            if f<0:assert remain;continue
            counts['targets']+=1;counts['allocations']+=len(ds)
            if remain:live.append((d['target'],remain));counts['surviving allocations']+=len(remain)
    print(counts,'surviving targets',len(live));print('first',live[:6])
if __name__=='__main__':
    import sys
    main(sys.argv[1])
