#!/usr/bin/env python3
"""Sieve combinations of two independent rational points for quartet (2,2,3,4)."""
import argparse
from array import array
from fractions import Fraction as F
from functools import lru_cache
import json
import math

K = 4953
P = (F(46228, 9), F(9542780, 27))
Q = (F(1045633, 49), F(1068641335, 343))
for x, y in [P, Q]:
    assert y*y == x**3 - 432*K*K


def add(p1, p2, prime=None):
    if p1 is None:
        return p2
    if p2 is None:
        return p1
    x1, y1 = p1
    x2, y2 = p2
    if x1 == x2:
        inverses = (y1+y2) % prime == 0 if prime else y1 == -y2
        if inverses:
            return None
        top, bottom = 3*x1*x1, 2*y1
    else:
        top, bottom = y1-y2, x1-x2
    slope = top*pow(bottom % prime, -1, prime) % prime if prime else top/bottom
    x = slope*slope-x1-x2
    y = slope*(x1-x)-y1
    return (x % prime, y % prime) if prime else (x, y)


def reduce_number(value, prime):
    return value.numerator*pow(value.denominator, -1, prime) % prime


def reduction(point, prime):
    if point is None or any(q.denominator % prime == 0 for q in point):
        return None
    return tuple(reduce_number(q, prime) for q in point)


def orbit(point, prime):
    reduced = reduction(point, prime)
    group = [None]
    while True:
        nxt = add(group[-1], reduced, prime)
        if nxt is None:
            return group
        group.append(nxt)
        assert len(group) < 2*prime+5


def build_test(prime):
    p_orbit, q_orbit = orbit(P, prime), orbit(Q, prime)
    squares = {i*i % prime for i in range(prime)}

    @lru_cache(maxsize=None)
    def possible(n, m):
        point = add(p_orbit[n], q_orbit[m], prime)
        if point is None or point[0] == 0:
            return True
        x, y = point
        inverse = pow(6*x, -1, prime)
        r, s = (36*K+y)*inverse % prime, (36*K-y)*inverse % prime
        return ((r in squares and -s % prime in squares)
                or (s in squares and -r % prime in squares))

    return len(p_orbit), len(q_orbit), possible


def square(q):
    return (q >= 0 and math.isqrt(q.numerator)**2 == q.numerator
            and math.isqrt(q.denominator)**2 == q.denominator)


def exact_test():
    def multiples(pt, bound):
        points = [None]
        for _ in range(bound):
            points.append(add(points[-1], pt))
        return points

    pm, qm = multiples(P, 6), multiples(Q, 6)
    primes = [11, 17, 19, 23, 29, 31, 37, 41, 43]
    checks = [(prime, *build_test(prime)) for prime in primes]
    hits = []
    for n in [i for i in range(-6, 7) if i]:
        px, py = pm[abs(n)]
        for m in range(1, 7):
            pt = add((px, -py if n < 0 else py), qm[m])
            x, y = pt
            assert y*y == x**3-432*K*K
            r, s = (36*K+y)/(6*x), (36*K-y)/(6*x)
            assert r**3+s**3 == K
            if (square(r) and square(-s)) or (square(s) and square(-r)):
                hits.append([n, m])
            for p, order_p, order_q, test in checks:
                red = reduction(pt, p)
                direct = True
                if red is not None and red[0] != 0:
                    rr, ss = reduce_number(r, p), reduce_number(s, p)
                    squares = {i*i % p for i in range(p)}
                    direct = ((rr in squares and -ss % p in squares)
                              or (ss in squares and -rr % p in squares))
                assert direct == test(n % order_p, m % order_q)
    return hits, 72*len(primes)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--bound', type=int, default=1000)
    parser.add_argument('--prime-limit', type=int, default=600)
    args = parser.parse_args()
    bound = args.bound
    width = 2*bound+1
    pending = array('I', (m*width+n+bound for m in range(1, bound+1)
                          for n in range(-bound, bound+1) if n))
    initial = len(pending)
    stages = []
    for prime in range(5, args.prime_limit):
        if not pending:
            break
        if (any(prime%d == 0 for d in range(2, math.isqrt(prime)+1))
                or 6*K % prime == 0
                or any(q.denominator % prime == 0 for q in (*P,*Q))):
            continue
        ord_p, ord_q, test = build_test(prime)
        pending = array('I', (code for code in pending
                        if test((code%width-bound)%ord_p, (code//width)%ord_q)))
        stages.append([prime, len(pending)])
    exact_hits, checks = exact_test()
    survivors = [[code%width-bound, code//width] for code in pending]
    assert set(map(tuple,exact_hits)) <= set(map(tuple,survivors))
    print(json.dumps(dict(coefficient=K, shape=[2,2,3,4], bound=bound, initial=initial,
                          survivors=survivors, stages=stages, exact_combinations=72,
                          exact_hits=exact_hits, comparison_checks=checks), indent=2))


if __name__ == '__main__':
    main()
