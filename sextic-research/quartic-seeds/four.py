#!/usr/bin/env python3
"""Check the four-input quartic obstruction against exact quartic identities."""
import csv
import hashlib
import json
import math
import re
from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path

ROOT=Path(__file__).parent
PATTERN=re.compile(r'(\d+)\^4 = (\d+)\^4 \+ (\d+)\^4 \+ (\d+)\^4 \+ (\d+)\^4')
URL='https://powersums.jorisperrenet.com/export.csv?category=4-1-4&sort=highest'


def check_identity(f,terms):
    assert min(terms)>0 and len(terms)==4 and sum(x**4 for x in terms)==f**4
    assert math.gcd(f,*terms)==1 and f%2
    u,=[x for x in terms if x%2]
    even=[x for x in terms if not x%2]
    g=math.gcd(*even)
    low=[x//g for x in even]
    assert len(low)==3 and g%2==0 and math.gcd(*low)==1
    k=f**6-sum(x**6 for x in terms)
    q=f**4+f*f*u*u+u**4
    s=q*sum(x**4 for x in low)-g*g*(f*f+u*u)*sum(x**6 for x in low)
    assert k>0 and s*g**4==(f*f+u*u)*k
    assert s%8==3*sum(x%2 for x in low)%8 and s%8 in {1,3,6}
    assert not math.isqrt(k)**2==k
    return s%8


def controls():
    limits=set()
    inputs=product(range(1,8,2),range(1,8,2),range(0,8,2),product(range(8),repeat=3))
    for f,u,g,terms in inputs:
        if not any(x%2 for x in terms):
            continue
        q=f**4+f*f*u*u+u**4
        s=q*sum(x**4 for x in terms)-g*g*(f*f+u*u)*sum(x**6 for x in terms)
        limits.add(s%8)
    assert limits=={1,3,6}
    cap=0
    allowed=set()
    for f,u in product(range(1,16,2),repeat=2):
        for m,n in product(range(1,13),repeat=2):
            q=Fraction(m,n)
            s=(f*f+u*u)*q*q
            if s.denominator==1:
                assert q.denominator%2==1
                allowed.add(int(s)%8)
                cap+=1
    assert allowed=={0,2} and allowed.isdisjoint(limits)
    assert (1**2+7**2)*Fraction(1,5)**2==2
    return cap


def main():
    cap=controls()
    counts=Counter()
    seen=set()
    path=ROOT/'four-catalogue.csv'
    with path.open(newline='') as stream:
        for row in csv.DictReader(stream):
            match=PATTERN.fullmatch(row['Identity'])
            assert match
            f,*terms=map(int,match.groups())
            key=(f,*sorted(terms))
            assert key not in seen
            seen.add(key)
            counts[check_identity(f,terms)]+=1
    historical=(353,30,120,272,315)
    assert historical not in seen
    legacy=check_identity(historical[0],historical[1:])
    print(json.dumps(dict(source=URL,sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                          independent_integral_square_controls=cap,distinct_catalogue_rows=len(seen),
                          scaled_residues_mod_8=dict(sorted(counts.items())),
                          additional_historical_example=dict(rhs=historical[0],bases=historical[1:],
                                                             scaled_residue_mod_8=legacy)),indent=2))


if __name__=='__main__':
    main()
