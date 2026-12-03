#!/usr/bin/env python3
"""Search the first interval forced by 7 and certify local solubility of the surviving curves."""
import argparse
import functools
import json
import math
from collections import Counter
from pathlib import Path

from sympy import factorint, primerange

GAP=7**6
SCALE=42**6
SMALL=[int(p) for p in primerange(11,401) if p%4==3]


def primitive_shapes(limit):
    if not GAP<limit<2*GAP:
        raise ValueError('this generator uses 7^6 < F < 2*7^6')
    for c in range(6,limit-GAP+1,6):
        if c%7==0:
            continue
        f=c+GAP
        start=7*((-c*pow(7,-1,243))%243)
        for a in range(start or 1701,GAP,1701):
            b=GAP-a
            if math.gcd(a,b,c)==1:
                yield a,b,c,f


def strip(n,p):
    v=0
    while n%p==0:
        n//=p
        v+=1
    return v,n


@functools.cache
def residues(p):
    sixth={pow(i,6,p) for i in range(p)}
    return {(x+y)%p for x in sixth for y in sixth}


def local(n,p):
    v,unit=strip(n,p)
    if p==2:
        return (v%6==0 and unit%8==1) or (v%6==1 and unit%4==1)
    if p==3:
        return v%6==0 and unit%9 in (1,2)
    if p%4==1:
        return True
    if v%6:
        return False
    if p>400:
        return True
    return unit%p in residues(p)


def integer_representations(n,fac):
    """Invert a divisor of x^6+y^6 and return all unordered positive integer pairs."""
    out=[]
    ds=[1]
    for p,ex in fac.items():
        ds=[d*p**i for d in ds for i in range(ex+1)]
    for s in ds:
        # s=x²+y², so s³-n=3s·(xy)².
        if s**3<=n or s**3>4*n:
            continue
        q,r=divmod(s**3-n,3*s)
        t=math.isqrt(q)
        if r or t*t!=q:
            continue
        total=math.isqrt(s+2*t)
        diff=math.isqrt(s-2*t)
        if total**2!=s+2*t or diff**2!=s-2*t or (total-diff)%2:
            continue
        x,y=(total-diff)//2,(total+diff)//2
        assert 0<x<=y and x**6+y**6==n
        out.append([x,y])
    return sorted(out)


def run(limit):
    tally=Counter()
    surviving=[]
    bad=[]
    for a,b,c,f in primitive_shapes(limit):
        tally['congruence_generated']+=1
        k=f**6-a**6-b**6-c**6
        n,r=divmod(k,SCALE)
        if r:continue
        tally['divisible_by_42_sixth']+=1
        if not all(local(n,p) for p in [2,3,7]):continue
        tally['passes_2_3_7']+=1
        if not all(local(n,p) for p in SMALL):continue
        tally['passes_primes_up_to_400']+=1
        fac={int(p):int(ex) for p,ex in factorint(n).items()}
        assert math.prod(p**ex for p,ex in fac.items())==n
        failed=next((p for p in fac if p>400 and not local(n,p)),None)
        if failed:
            bad.append(dict(bases=[a,b,c],rhs=f,prime=failed,valuation=fac[failed]))
            continue
        pairs=integer_representations(n,fac)
        surviving.append(dict(bases=[a,b,c],rhs=f,normalized_residual=n,
                              factorization=fac,integral_sixth_pairs=pairs))
    return dict(limit=limit,common_scale=42,counts=tally,locally_soluble=surviving,bad_prime_obstructions=bad)


def controls():
    most=0
    for x in range(1,20):
        for y in range(x,21):
            n=x**6+y**6
            fac=factorint(n)
            assert all(local(n,int(p)) for p in set(SMALL+[2,3,7]).union(fac))
            assert [x,y] in integer_representations(n,fac)
            most+=1
    return most


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--max-f',type=int,default=120000)
    args=parser.parse_args()
    result=run(args.max_f)
    result['positive_controls']=controls()
    print(json.dumps(result,indent=2))
