#!/usr/bin/env python3
"""Enumerate integral Gaussian seeds and all single split-prime denominator orbits."""
from pathlib import Path
from itertools import product
from collections import Counter
from math import isqrt
import json,sys
from sympy import integer_nthroot, isprime
from basepoints import two_squares
from rotations import certify

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'linear-seeds'))
from search import local,SMALL
SMALL_PLACES=(2,3,7,*SMALL)
SPLIT=tuple(p for p in range(5,1001,4) if all(p%d for d in range(2,isqrt(p)+1)))

def gaussian(a,b):
    x,y=a;u,v=b
    return x*u-y*v,x*v+y*u


def powers(z,n):
    A=(1,0)
    for _ in range(n):
        A=gaussian(A,z)
    return A


def easy_factors(n):
    out={}
    for p in (2,3,5,7,11,13,17,19,23,29,31,37,41,43,47):
        while n%p==0:
            out[p]=out.get(p,0)+1
            n//=p
    if n>1:
        if n%4!=1 or not isprime(n):
            return None
        out[n]=1
    return out


def representations(fac):
    out=[(1,0)]
    for p,e in sorted(fac.items()):
        if p==2:
            options=[powers((1,1),e)]
        elif p%4==3:
            assert not e%2
            options=[(p**(e//2),0)]
        else:
            a,b=two_squares(p)
            options=[gaussian(powers((a,b),j),powers((a,-b),e-j)) for j in range(e+1)]
        out=[gaussian(z,v) for z,v in product(out,options)]
    return sorted({tuple(sorted(map(abs,z))) for z in out})


def select(n,limit=None):
    if limit is None:
        limit=int(integer_nthroot(n,6)[0])
    for t in range(1,limit+1):
        m=n-t**6
        if m<=0:
            break
        if not all(local(m,p) for p in SMALL_PLACES):
            continue
        fac=easy_factors(m)
        if fac is None or not all(local(m,p) for p in fac):
            continue
        reps=representations(fac)
        assert reps and all(u*u+v*v==m for u,v in reps)
        return t,fac,reps
    return None


if __name__=='__main__':
    rows=json.loads((HERE/'basepoints.json').read_text())
    out=[]
    for i,row in enumerate(rows):
        ans=select(row['N'])
        if ans:
            t,fac,reps=ans
            out.append(dict(i=i,t=t,fac=fac,reps=reps))
    (HERE/'circles.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
    print('everywhere locally soluble circle fibres found',len(out),'integral circle seeds',sum(len(x['reps']) for x in out),flush=True)
    certs=[]
    counts=Counter()
    for row in out:
        for j,(u,v) in enumerate(row['reps']):
            for ell in SPLIT:
                a,b=two_squares(ell)
                cert=certify((row['t']**3,u,v),(a,b,0,0))
                certs.append([row['i'],j,ell,cert])
                counts['all_integers' if 'bound' not in cert else 'bounded_only']+=1
    (HERE/'circle-orbits.json').write_text(json.dumps(certs,separators=(',',':'))+'\n')
    print('norm seed-orbit counts',dict(counts),'split primes',SPLIT)
