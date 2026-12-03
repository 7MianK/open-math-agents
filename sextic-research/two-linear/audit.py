#!/usr/bin/env python3
"""Independent shell enumeration, local residue checks and recovery controls."""
import itertools
import json
import math
from pathlib import Path

from search_pairs import search
from regions import ANISO,local

ROOT=Path(__file__).parent
primes=[p for p in range(5,401) if all(p%d for d in range(2,math.isqrt(p)+1))]
no_zero=[]
for p in primes:
    sixth={pow(i,6,p) for i in range(p)}
    if not any((p-1-a)%p in sixth for a in sixth):
        no_zero.append(p)
assert no_zero==list(ANISO)
native={}
for p in (2,3,*no_zero):
    m={2:64,3:81}.get(p,p)
    sixth={pow(x,6,m) for x in range(m)}
    units={pow(x,6,m) for x in range(m) if x%p}
    native[p]=(m,{(x+y+z)%m for x in units for y in sixth for z in sixth})

def local_independent(n,p):
    j=0
    while n%p==0:
        n//=p;j+=1
    m,allowed=native[p]
    return (n*p**(j%6))%m in allowed

def check_rows(limit,claimed):
    found=[]
    for b in range(243,limit,243):
        for a in range(117649,limit-b+1,117649):
            if math.gcd(a,b)!=1:continue
            n,r=divmod((a+b)**6-a**6-b**6,42**6)
            if r==0 and all(local_independent(n,p) for p in native):
                found.append([a+b,a,b,n])
    assert sorted(found)==claimed

def planted():
    ns={x**6+y**6+z**6 for x,y,z in itertools.combinations_with_replacement(range(1,11),3)}
    data=[(k,0,0,k) for k in ns]
    observed=search(data,1)['hits']
    expected=[]
    for x,y,z in itertools.combinations_with_replacement(range(1,13),3):
        n=x**6+y**6+z**6
        if n in ns:
            expected.append([n,x,y,z,1])
    assert {tuple(r) for r in observed}=={tuple(r) for r in expected}
    n=164634914
    assert [n,5,44,117,5] in search([(n,0,0,n)],5)['hits']
    return len(observed)

if __name__=='__main__':
    j=json.loads((ROOT/'five-million.json').read_text())
    check_rows(j['bound'],j['rows'])
    for p in native:
        for e in range(12):
            for unit in range(1,101):
                if unit%p:
                    n=p**e*unit
                    assert local(n,p)==local_independent(n,p)
    print(json.dumps(dict(no_primitive_zero_primes=no_zero,independent_pairs=len(j['rows']),
                          denominator_one_positive_controls=planted(),denominator_five_control=[5,44,117]),indent=2))
