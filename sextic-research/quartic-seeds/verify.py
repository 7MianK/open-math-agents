#!/usr/bin/env python3
"""Verify the archived quartic identities and elementary obstruction."""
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
IDENTITY=re.compile(r'(\d+)\^4 = (\d+)\^4 \+ (\d+)\^4 \+ (\d+)\^4')
CATALOGUE='https://powersums.jorisperrenet.com/export.csv?category=4-1-3&sort=highest'


def odd_unit(n):
    """Odd unit mod 4 of a nonzero rational."""
    q=Fraction(n)
    def unit(x):
        return x//(abs(x)&-abs(x))
    return unit(q.numerator)*unit(q.denominator)%4


def even_factors(f,u,g,v,w):
    q=f**4+f*f*u*u+u**4
    return (v**4+w**4)*q-g*g*(f*f+u*u)*(v**6+w**6)


def modular_controls():
    values={even_factors(f,u,g,v,w)%8 for f,u,g,v,w in product(range(8),repeat=5)
            if f%2==u%2==1 and g%2==0 and (v%2 or w%2)}
    assert values=={3,6}
    sums={(x*x+y*y)%8 for x,y in product(range(8),repeat=2)}
    assert sums=={0,1,2,4,5} and not values&sums
    count=0
    for x,y,z in product(range(1,21),repeat=3):
        assert odd_unit(Fraction(x**6+y**6,z**6))==1
        count+=1
    return count


def main():
    positive_controls=modular_controls()
    seen=set()
    s_residues=Counter()
    examples=[]
    path=ROOT/'catalogue.csv'
    with path.open(newline='') as stream:
        for row in csv.DictReader(stream):
            match=IDENTITY.fullmatch(row['Identity'])
            assert match,row
            f,*terms=map(int,match.groups())
            key=(f,*sorted(terms))
            assert key not in seen
            seen.add(key)
            assert all(a>0 for a in terms) and math.gcd(f,*terms)==1
            assert sum(a**4 for a in terms)==f**4
            odd=[a for a in terms if a%2]
            v,w=[a for a in terms if a%2==0]
            assert len(odd)==1 and f%2==1
            u=odd[0]
            g=math.gcd(v,w)
            k=f**6-sum(a**6 for a in terms)
            assert k>0 and odd_unit(k)==3
            s=even_factors(f,u,g,v//g,w//g)
            assert s*g**4==(f*f+u*u)*k and s%8 in {3,6}
            s_residues[s%8]+=1
            if f in {422481,20615673}:
                examples.append(dict(bases=key[1:],rhs=f,residual=k,
                                     normalized_residue=s%8))
    assert {r['rhs'] for r in examples}=={422481,20615673}
    print(json.dumps(dict(source=CATALOGUE,sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                          distinct_primitive_rows=len(seen),obstructed_rows=sum(s_residues.values()),
                          scaled_residues_mod_8=s_residues,positive_rational_controls=positive_controls,
                          examples=examples),indent=2))


if __name__=='__main__':
    main()
