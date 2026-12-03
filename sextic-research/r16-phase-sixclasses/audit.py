"""Replay eliminated labels by direct source-point counting; test affine and pole controls."""
from itertools import combinations_with_replacement as comb
from pathlib import Path
from math import prod,gcd
from sympy import factorint,primerange,sqrt_mod
from six import labels,local,orbit,table
import json
def sf6(x):
    return prod(int(p)**(int(e)%6) for p,e in factorint(x).items())
def controls(a,b,e,t):
    bases=(a,b,e);assert gcd(gcd(a,b),gcd(e,t))==1
    n,r=divmod(sum(i*i for i in bases),t*t);assert not r
    m,r=divmod(sum(i**6 for i in bases),t**6);assert not r
    norms=[a*a+b*b,b*b+e*e,e*e+a*a]
    k,r=divmod(prod(norms),t**6);assert not r
    true=tuple(sorted(map(sf6,norms)))
    for p in primerange(7,800):
        if p%6!=1 or k%p==0:continue
        L,_=table(p);assert orbit([L[d%p] for d in true]) in local(n,k,m,p)
    if t>1:
        assert t%12==1 and k%t and sum(v%t==0 for v in norms)==1
    return [a,b,e,t,n,k,m,true]

def audit(f,c,classes,primes):
    n=f*f+c*c;k=c*c*(f**4+f*f*c*c+c**4);m=f**6-2*c**6
    rows=labels(k,{tuple(sorted(classes))});result=[len(rows)]
    for p in primes:
        powers={pow(v,6,p) for v in range(1,p)}
        squares={v*v%p for v in range(1,p)}
        # Each unit coset is identified by its least positive residue.
        coset={i:min((i*s)%p for s in powers) for i in range(1,p)}
        def label(trip):
            return min(tuple(sorted(coset[i*x%p] for x in trip)) for i in squares)
        sq={0,*squares}
        allowed=set()
        for x,y in comb(sorted(sq),2):
            z=(n-x-y)%p
            if z<y or z not in sq or (x**3+y**3+z**3-m)%p:continue
            allowed.add(label(tuple((n-i)%p for i in (x,y,z))))
        if p%4==1:
            # Common square scaling permits setting one unit pair to 1.
            allowed.add(label([1,p-1,(-k)%p]))
        rows={r for r in rows if label([u%p for u in r]) in allowed}
        result.append(len(rows))
    assert not rows
    return result
if __name__=='__main__':
    t=13;r=int(sqrt_mod(-1,t**6));r+=t**6 if (r*r+1)%t**7==0 else 0
    print('planted controls',controls(1,84,168,1),controls(t,84,84*r,t))
    print(67961,audit(67961,8400,[1,1,21663240801173305441],[19,37,67,79,127,733]))
    print(97795,audit(97795,48216,[1,7173360961,16603928401],[31,37,43,73]))
