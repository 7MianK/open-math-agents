"""Check every residual, with sixth-power scaling and Gaussian sixth-power allocations."""
from functools import cache
from itertools import product
from math import gcd, isqrt, prod
import json
from pathlib import Path

HERE=Path(__file__).resolve().parent
def multiply(z,w):
    a,b=z;c,d=w
    return (a*c-b*d,a*d+b*c)

def power(z,n):
    h=(1,0)
    while n>0:
        if n%2:h=multiply(h,z)
        z=multiply(z,z);n//=2
    return h

@cache
def split_prime(p):
    if p==2:return 1,1
    assert p%4==1
    u=2
    while pow(u,(p-1)//2,p)!=p-1:u+=1
    s=pow(u,(p-1)//4,p)
    assert (s*s+1)%p==0
    a,b=p,s
    while b*b>p:a,b=b,a%b
    c=isqrt(p-b*b)
    assert b*b+c*c==p
    return b,c

@cache
def images(p,m):
    cubes={pow(t,3,m) for t in range(m)}
    assert m % p == 0 and m > 1
    dirs=[(1,t) for t in range(m)]+[(t,1) for t in range(0,m,p)]
    values={tuple(x%m for x in power(z,6)) for z in dirs}
    return cubes,values

@cache
def passes(p,m,a,b):
    cubes,sixths=images(p,m)
    for c,d in sixths:
        x,y=(a*c-b*d)%m,(b*c+a*d)%m
        if x%p==y%p==0:continue
        if x in cubes and y in cubes:return True
    return False

def test(r,ps,es):
    assert len(ps)==len(set(ps)) and prod(p**e for p,e in zip(ps,es))==r
    reduced={p:e%6 for p,e in zip(ps,es) if e%6}
    if any(p%4==3 for p in reduced):return {'reason':'inert prime'}
    if reduced.get(2,0)>1:return {'reason':'valuation at 2'}
    ds={(1,0)}
    for p,e in reduced.items():
        a,b=power(split_prime(p),e)
        ds={multiply(z,(a,b*sign)) for sign in (-1,1) for z in ds}
    if not ds:raise ValueError('empty coefficient list')
    for p,m in [(3,9),(2,64),(7,7),(13,13),(19,19),(31,31),(37,37),(43,43),(3,27),(7,49),(13,169),(19,361),(31,961),(37,1369),(43,1849),(5,125),(61,61),(67,67),(73,73),(79,79),(97,97),(103,103),(109,109),(127,127),(139,139),(151,151),(157,157),(163,163),(181,181),(193,193),(199,199)]:
        ds={z for z in ds if passes(p,m,z[0]%m,z[1]%m)}
        if not ds:return {'reason':f'mod {m}'}
    # At an odd p|R, exactly one projection of a coefficient to F_p is zero.
    # The other, multiplied by a sixth power, must equal twice an integer cube.
    for p in reduced:
        if p%12!=1: continue
        a,b=split_prime(p)
        i=(a*pow(b,-1,p))%p
        assert i*i%p==p-1
        keep=set()
        for z in ds:
            proj=[(z[0]+sign*i*z[1])%p for sign in (-1,1)]
            assert proj.count(0)==1
            unit=max(proj)*pow(2,-1,p)%p
            if pow(unit,(p-1)//3,p)==1:keep.add(z)
        ds=keep
        if not ds:return {'reason':'ramified cubic residue'}
    for p in range(211,2001,6):
        if any(p%d==0 for d in range(2,isqrt(p)+1)):continue
        ds={z for z in ds if passes(p,p,z[0]%p,z[1]%p)}
        if not ds:return {'reason':f'mod {p}'}
    return {'reason':'survives','coefficients':sorted(ds)}

def main():
    from collections import Counter
    for u,v in [(1,1),(2,1),(3,1),(3,2),(4,1)]:
        r=u**6+v**6
        ps=[];es=[];x=r;d=2
        while d*d<=x:
            if x%d==0:
                k=0
                while x%d==0:x//=d;k+=1
                ps.append(d);es.append(k)
            d+=1
        if x>1:ps.append(x);es.append(1)
        assert test(r,ps,es)['reason']=='survives'
        if 5 not in ps:
            assert test(5**6*r,ps+[5],es+[6])['reason']=='survives'
    records=[json.loads(l) for l in (HERE.parent / 'factors.jsonl').read_text().splitlines()]
    certificates=json.loads((HERE/'all-pratt.json').read_text())
    @cache
    def verified_prime(n):
        if n==2:return True
        row=certificates[str(n)]
        fs={int(p):e for p,e in row['factors'].items()}
        assert all(1<p<n and e>0 and verified_prime(p) for p,e in fs.items())
        assert prod(p**e for p,e in fs.items())==n-1
        a=row['generator']
        assert pow(a,n-1,n)==1
        assert all(gcd(pow(a,(n-1)//p,n)-1,n)==1 for p in fs)
        return True
    assert all(verified_prime(p) for r,ps,es in records for p in ps)
    result={str(r):test(r,ps,es) for r,ps,es in records}
    assert len(records)==len(result)
    dd={'records':len(records),'counts':dict(Counter(x['reason'] for x in result.values())),'results':result}
    (HERE/'all-results.json').write_text(json.dumps(dd,indent=2)+'\n')
    print(dd['counts'])
if __name__=='__main__':main()
