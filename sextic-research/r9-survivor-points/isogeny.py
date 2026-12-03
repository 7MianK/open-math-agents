#!/usr/bin/env python3
"""Upper bounds on both Mordell 3-isogeny descent images, using necessary local tests."""
from collections import Counter
from functools import cache
from itertools import product
from math import gcd,isqrt,prod
from pathlib import Path
from sympy import factorint, sqrt_mod
import json
from pari_ranks import rows

ROOT=Path(__file__).resolve().parent
def strip(z,p):
    assert z
    e=0
    while z%p==0:
        z//=p;e+=1
    return e,z

@cache
def residues(modulus):
    return {(n**3%modulus, n%3!=0) for n in range(modulus)}

def diagonal(terms,p):
    parts=[strip(x,p) for x in terms]
    es=[e%3 for e,_ in parts]
    if p!=3:
        if len(set(es))==3:return False
        if len(set(es))==1:return True
        same=next(e for e in es if es.count(e)==2)
        a,b=[v for e,(_,v) in zip(es,parts) if e==same]
        return p%3!=1 or pow(-a*pow(b,-1,p)%p,(p-1)//3,p)==1
    m=27
    a,b,c=[(3**e)*v%m for e,(_,v) in zip(es,parts)]
    last={(c*z%m,ok) for z,ok in residues(m)}
    for x,ox in residues(m):
        for y,oy in residues(m):
            target=(-a*x-b*y)%m
            if (target,True) in last or ((ox or oy) and (target,False) in last):return True
    return False

def rational_side(d,ps):
    kept=[];fail=Counter()
    for es in product(range(3),repeat=len(ps)):
        k=prod(p**e for p,e in zip(ps,es))
        bad=next((p for p in sorted(set(ps)|{3}) if not diagonal((1,-k*k,-d*k),p)),None)
        if bad:fail[bad]+=1
        else:kept.append(k)
    return kept,dict(fail)

def mul(a,b):
    x,y=a;u,v=b
    return x*u-y*v,x*v+y*u-y*v
def conj(a):
    x,y=a;return x-y,-y
def fieldpow(a,n,p):
    r=(1,0)
    while n:
        if n&1:r=tuple(z%p for z in mul(r,a))
        a=tuple(z%p for z in mul(a,a));n//=2
    return r

@cache
def eisenstein_prime(p):
    for y in range(1,isqrt(4*p//3)+1):
        t=isqrt(4*p-3*y*y)
        if t*t==4*p-3*y*y and (y+t)%2==0:
            z=((y+t)//2,y)
            assert mul(z,conj(z))==(p,0)
            return z
    raise AssertionError(p)

@cache
def omega_lift(p):
    r=int(sqrt_mod(-3,p))
    r=(r-1)*pow(2,-1,p)%p
    m=p
    for _ in range(5):
        t=(r*r+r+1)//m
        r+=(-t*pow(2*r+1,-1,p)%p)*m
        m*=p
    assert (r*r+r+1)%m==0
    return r

@cache
def primitive_pairs(m):
    return [(a,b) for a in range(m) for b in range(m) if a%3 or b%3]

def at_three(z,den,d):
    m=27
    x,y=(v%m for v in z)
    targets={(3*d*den*k)%m for k,_ in residues(m)}
    for u,v in primitive_pairs(m):
        if (y*u**3+3*(x-y)*u*u*v-3*x*u*v*v+y*v**3)%m in targets:
            return True
    # If u,v both vanish modulo 3, the homogeneous coordinate w must be a unit.
    return 3*d*den%27==0

def eisenstein_side(d,ps):
    split=[p for p in ps if p%3==1]
    kept=[];fail=Counter()
    for ei in product((-1,0,1),repeat=len(split)):
        for unit in [(1,0),(0,1),(-1,-1)]:
            z=unit;den=1
            for p,e in zip(split,ei):
                if e:
                    w=eisenstein_prime(p)
                    if e<0:w=conj(w)
                    z=mul(z,mul(w,w));den*=p
            assert mul(z,conj(z))==(den**2,0)
            bad=None
            for p in ps:
                if p%3==2:
                    b=tuple(v*pow(den,-1,p)%p for v in z)
                    if fieldpow(b,(p*p-1)//3,p)!=(1,0):bad=p;break
                elif p%3==1:
                    r=omega_lift(p)
                    m,n=z
                    if not diagonal((m+n*r,-(m+n*(-1-r)),-3*d*den*(1+2*r)),p):
                        bad=p;break
            if bad is None and not at_three(z,den,d):bad=3
            if bad:fail[bad]+=1
            else:kept.append([*z,den])
    return kept,dict(fail)

def power_bound(n):
    # If a finite ambient candidate set has n elements, the largest possible
    # subgroup of exponent three has order the greatest power of 3 <= n.
    p=0
    while 3**(p+1)<=n:p+=1
    return p

def certificate(row):
    d,a,b,h=row
    ps=sorted(int(p) for p in factorint(d))
    r,rf=rational_side(d,ps)
    e,ef=eisenstein_side(d,ps)
    assert 1 in r and [1,0,1] in e
    return dict(a=a,b=b,d=d,rational_kept=r,eisenstein_kept=e,rational_rejections=rf,
                eisenstein_rejections=ef,rank_upper=power_bound(len(r))+power_bound(len(e))-1)
if __name__=='__main__':
    rs=[certificate(r) for r in rows()]
    print('rank upper frequencies',Counter(r['rank_upper'] for r in rs))
    (ROOT/'isogeny.json').write_text(json.dumps(rs,separators=(',',':'))+'\n')
