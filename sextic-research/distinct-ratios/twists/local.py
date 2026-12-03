#!/usr/bin/env python3
"""Necessary squareclass tests in the two 2-isogeny descents."""
import itertools
import json
import math
from pathlib import Path
from sympy.ntheory.residue_ntheory import sqrt_mod

FACTORS = [[2151771492814298437800505981738994544673],
           [1657,20157575398844519330833484640895734415537]]


def small_place(delta, a, b, prime, exponent):
    modulus=prime**exponent
    squares={w*w % modulus for w in range(modulus)}
    c=b//delta
    def test(u,v):
        return (delta*u**4+a*u*u*v*v+c*v**4)%modulus in squares
    return (any(test(u,1) for u in range(modulus))
            or any(test(1,v) for v in range(0,modulus,prime)))


def twist_divisor(delta,a,b,p):
    c=b//delta
    def square(z):
        return pow(z%p,(p-1)//2,p) in (0,1)
    if delta%p:
        # A primitive solution has u a unit, or else v a unit and p divides u.
        return square(delta) or square(c//(p*p))
    # Divide the quartic by p; its value must be zero mod p since w² is divisible by p.
    # Both u and v must be units here. Write s=(u/v)² and solve the quadratic.
    aa,bb,cc=delta//p,a//p,c//p
    discriminant=bb*bb-4*aa*cc
    root=sqrt_mod(discriminant%p,p)
    if root is None:
        return False
    roots=[(-bb+sign*int(root))*pow(2*aa,-1,p)%p for sign in (-1,1)]
    return any(s and square(s) for s in roots)


def squareclasses(d,primes,dual):
    a,b=(2*d,-3*d*d) if dual else (-d,d*d)
    support=[3,*primes] if dual else primes
    possibilities={math.prod(subset)*sign for n in range(len(support)+1)
                   for subset in itertools.combinations(support,n)
                   for sign in ([-1,1] if dual else [1])}
    survives=[]
    rejected={}
    for delta in sorted(possibilities):
        places=[]
        for p,n in [(2,9),(3,6)]:
            if not small_place(delta,a,b,p,n):
                places.append(p)
        for p in primes:
            if not twist_divisor(delta,a,b,p):
                places.append(p)
        if places:
            rejected[delta]=places
        else:
            survives.append(delta)
    return dict(survives=survives,rejected=rejected)


if __name__=='__main__':
    output=[]
    for primes in FACTORS:
        d=math.prod(primes)
        primary=squareclasses(d,primes,False)
        dual=squareclasses(d,primes,True)
        bound=(len(primary['survives'])*len(dual['survives'])//4).bit_length()-1
        output.append(dict(d=d,primary=primary,dual=dual,rank_upper_from_isogenies=bound))
    print(json.dumps(output,indent=2))
