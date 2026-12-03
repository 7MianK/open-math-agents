"""Projective binary sextics for two fixed base proportions in each ternary residual."""
import argparse
import functools
import json
import math
from collections import Counter
from pathlib import Path
from sympy import factorint,primerange

ROOT=Path(__file__).parent.resolve()
PRIMES=[int(p) for p in primerange(5,401)]
GOOD=[p for p in PRIMES if p%6==1]

@functools.cache
def fac(n):
    return {int(p):int(e) for p,e in factorint(n).items()}

@functools.cache
def powers(m):
    return {pow(x,6,m) for x in range(m)}

@functools.cache
def unit_sums(p,h):
    v=powers(p)
    return {(a+h*b)%p for a in v for b in v}

def sixth(x,p):
    return pow(x,(p-1)//math.gcd(6,p-1),p)==1

def coeff(x,p,e):
    return (x//p**e)*p**(e%6)

@functools.cache
def primitive2(p,m,c):
    a,b,d=c
    v=powers(m)
    for z,x,y in [(a,b,d),(b,a,d),(d,a,b)]:
        xv={(-z-x*t)%m for t in v}
        if any((y*t)%m in xv for t in v):return True
    return False

def test(n,h,hn):
    nf=fac(n)
    # A coefficient with non-sixfold valuation forces sixth-character agreement
    # between the other two when their valuations coincide modulo six.
    for p in nf:
        if p<=3:continue
        v=nf[p];w=hn.get(p,0)
        if v%6==w%6==0:continue
        if w%6==0:
            if not sixth((-h//(p**w))%p,p):return 'bad_N'
        elif v%6==0:
            if not sixth((n//p**v)%p,p):return 'bad_H'
        elif v%6==w%6:
            if not sixth((n//p**v)*pow((h//p**w)%p,-1,p)%p,p):return 'bad_both'
        else:return 'three_valuations'
    for p,w in hn.items():
        if p>3 and p not in nf and w%6 and not sixth(n%p,p):return 'bad_H'
    for p,m in [(2,64),(3,81),(2,512),(3,729)]:
        a=coeff(h,p,hn.get(p,0))%m
        b=-coeff(n,p,nf.get(p,0))%m
        if not primitive2(p,m,(1,a,b)):return f'mod_{m}'
    for p in GOOD:
        v=nf.get(p,0);w=hn.get(p,0)
        if v%6 or w%6:continue
        a=(h//p**w)%p
        b=(n//p**v)%p
        if not sixth(-a%p,p) and b not in unit_sums(p,a):return f'mod_{p}'
    return 'survives'

def go(rows,cap):
    ratio=[(a,b,a**6+b**6) for b in range(1,cap+1) for a in range(1,b+1) if math.gcd(a,b)==1]
    ans=[];counts=Counter()
    for f,aa,bb,n in rows:
        for a,b,h in ratio:
            reason=test(n,h,fac(h))
            counts[reason]+=1
            if reason=='survives':ans.append([f,n,a,b,h])
    return dict(cap=cap,seeds=len(rows),ratios=len(ratio),counts=counts,survivors=ans)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--cap',type=int,default=50);p.add_argument('--first',action='store_true')
    a=p.parse_args();rows=json.loads((ROOT.parent/'two-linear'/'five-million.json').read_text())['rows']
    print(json.dumps(go(rows[:1] if a.first else rows,a.cap),separators=(',',':')))
