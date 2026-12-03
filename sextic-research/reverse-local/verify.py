#!/usr/bin/env python3
"""Check the finite part of the four-sixth-powers local classification."""
import argparse
import itertools
import json
import math


def primes_below(bound):
    return [p for p in range(2, bound)
            if all(p % d for d in range(2, math.isqrt(p)+1))]


def minus_one_witness(prime):
    roots = {}
    for a in range(prime):
        roots.setdefault(pow(a,6,prime), a)
    for x,y in itertools.combinations_with_replacement(roots,2):
        z=(-1-x-y) % prime
        if z in roots:
            a,b,c=roots[x],roots[y],roots[z]
            assert (a**6+b**6+c**6+1) % prime == 0
            return [a,b,c]
    return None


def positive_integer_tests(k):
    if k <= 0:
        raise ValueError('expected a positive coefficient')
    results = {}
    for p,modulus in [(2,8),(3,9),(7,7),(31,31)]:
        unit,valuation=k,0
        while unit % p == 0:
            unit //= p
            valuation+=1
        residue=(unit*p**(valuation%6)) % modulus
        results[p] = (valuation%6 == 0 if p==31 else 1 <= residue <= 4)
    return results


def finite_certificate():
    # p = 3 mod 4 is the only case requiring the finite check.
    small={}
    for p in primes_below(401):
        if p>=5 and p%4==3:
            small[p]=minus_one_witness(p)
    assert [p for p,w in small.items() if w is None] == [7,31]
    sixths={pow(i,6,31) for i in range(31)}
    assert sixths=={0,1,2,4,8,16}
    nontrivial_sums={sum(row)%31 for row in itertools.product(sixths,repeat=4) if any(row)}
    assert nontrivial_sums==set(range(1,31))
    examples=[]
    for u,v,only in [(22,21,2),(15,14,3),(7,6,7),(43,21,31),(43,42,None)]:
        k=u**6-v**6
        assert math.gcd(u,v)==1
        failed=[p for p,ok in positive_integer_tests(k).items() if not ok]
        assert failed==([only] if only else [])
        examples.append(dict(U=u,V=v,K=k,failing=failed))
    # Known sums of four positive integer sixth powers must pass all four tests.
    for row in itertools.combinations_with_replacement(range(1,12),4):
        assert all(positive_integer_tests(sum(a**6 for a in row)).values())
    return dict(small_prime_minus_one_witnesses=small,examples=examples)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--ratio',nargs=2,type=int,metavar=('U','V'))
    args=parser.parse_args()
    if args.ratio is None:
        print(json.dumps(finite_certificate(),indent=2))
    else:
        u,v=args.ratio
        if v<=0 or u<=v:
            parser.error('the ratio must have U>V>0')
        print(json.dumps(positive_integer_tests(u**6-v**6),indent=2))
