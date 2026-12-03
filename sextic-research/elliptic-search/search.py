#!/usr/bin/env python3
"""Search selected cubic curves for signed rational squares using exact arithmetic."""
import argparse
import itertools
import json
import math
from fractions import Fraction
from functools import lru_cache


@lru_cache(maxsize=None)
def factorization(value):
    factors = {}
    divisor = 2
    while divisor * divisor <= value:
        while value % divisor == 0:
            factors[divisor] = factors.get(divisor, 0) + 1
            value //= divisor
        divisor = 3 if divisor == 2 else divisor + 2
    if value > 1:
        factors[value] = 1
    return factors


def divisors_of_scaled_cube(coefficient, denominator):
    factors = factorization(coefficient).copy()
    for prime, exponent in factorization(denominator).items():
        factors[prime] = factors.get(prime, 0) + 3 * exponent
    divisors = [1]
    for prime, exponent in factors.items():
        powers = [prime**k for k in range(exponent + 1)]
        divisors = [value * power for value in divisors for power in powers]
    return divisors


def small_points(coefficient, denominator_bound):
    for w in range(1, denominator_bound + 1):
        total = coefficient * w**3
        for d in divisors_of_scaled_cube(coefficient, w):
            delta = 4 * (total // d) - d * d
            if delta < 0 or delta % 3:
                continue
            difference = math.isqrt(delta // 3)
            if delta != 3 * difference**2 or (d + difference) % 2:
                continue
            u = (d + difference) // 2
            v = d - u
            if math.gcd(u, v, w) == 1:
                assert u**3 + v**3 == total
                yield u, v, w


def mordell_point(coefficient, seed):
    u, v, w = seed
    x = Fraction(12 * coefficient * w, u + v)
    y = Fraction(36 * coefficient * (u - v), u + v)
    assert y*y == x**3 - 432 * coefficient**2
    return x, y


def signed_square_pair(r, s):
    def square(q):
        return (q >= 0 and math.isqrt(q.numerator)**2 == q.numerator
                and math.isqrt(q.denominator)**2 == q.denominator)
    return (square(r) and square(-s)) or (square(-r) and square(s))


def exact_first_multiples(coefficient, point, count):
    """Independent affine rational addition and inversion for small multipliers."""
    x0, y0 = point
    current = point
    hits = []
    for index in range(1, count + 1):
        if current is None:
            current = point
            continue
        x, y = current
        if x:
            r = (36*coefficient + y) / (6*x)
            s = (36*coefficient - y) / (6*x)
            assert r**3 + s**3 == coefficient
            if r*s and signed_square_pair(r, s):
                hits.append(index)
        if x == x0 and y == -y0:
            current = None
        else:
            slope = (3*x*x / (2*y) if x == x0
                     else (y - y0) / (x - x0))
            next_x = slope*slope - x - x0
            current = (next_x, slope*(x - next_x) - y)
    return hits


def square_residues_for_multipliers(coefficient, point, prime):
    """Return the order of P mod p and multiplier classes still possible."""
    x, y = point
    px = x.numerator * pow(x.denominator, -1, prime) % prime
    py = y.numerator * pow(y.denominator, -1, prime) % prime
    squares = {i*i % prime for i in range(prime)}
    allowed = {0}  # The residue zero gives the point at infinity.
    rx, ry = px, py
    # Hasse's bound gives group order <= p+1+2 sqrt(p) < 2p+5.
    for index in range(1, 2*prime + 5):
        if rx == 0:
            allowed.add(index)
        else:
            inverse = pow(6*rx, -1, prime)
            r = (36*coefficient + ry)*inverse % prime
            s = (36*coefficient - ry)*inverse % prime
            if ((r in squares and -s % prime in squares)
                    or (s in squares and -r % prime in squares)):
                allowed.add(index)
        if rx == px and (ry + py) % prime == 0:
            return index + 1, allowed
        if rx == px:
            slope = 3*rx*rx * pow(2*ry, -1, prime) % prime
        else:
            slope = (ry - py)*pow((rx - px) % prime, -1, prime) % prime
        next_x = (slope*slope - rx - px) % prime
        rx, ry = next_x, (slope*(rx - next_x) - ry) % prime
    raise AssertionError('Hasse bound exceeded')


def sieve(coefficient, point, bound, primes):
    pending = set(range(1, bound + 1))
    used = []
    for prime in primes:
        if not pending:
            break
        if (6*coefficient*point[0].denominator*point[1].denominator) % prime == 0:
            continue
        period, allowed = square_residues_for_multipliers(coefficient, point, prime)
        pending = {n for n in pending if n % period in allowed}
        used.append(prime)
    return sorted(pending), used


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--max-entry', type=int, default=9)
    parser.add_argument('--max-denominator', type=int, default=170)
    parser.add_argument('--multiples', type=int, default=1_000_000)
    parser.add_argument('--prime-limit', type=int, default=600)
    args = parser.parse_args()
    shapes = [a for a in itertools.combinations_with_replacement(
        range(1, args.max_entry + 1), 4) if math.gcd(*a) == 1]
    seeds = {}
    for shape in shapes:
        coefficient = sum(x**6 for x in shape)
        for pt in small_points(coefficient, args.max_denominator):
            seeds[(shape, pt)] = 'common-denominator scan'
    initial_count = len(seeds)
    # The generator of LMFDB 121203.c1 gives this cubic point.
    seeds.setdefault(((1, 1, 1, 2), (5353, 1208, 1323)), 'LMFDB generator')
    primes = [p for p in range(5, args.prime_limit)
              if all(p % d for d in range(2, math.isqrt(p) + 1))]
    rows = []
    for (shape, seed), source in sorted(seeds.items()):
        coefficient = sum(x**6 for x in shape)
        point = mordell_point(coefficient, seed)
        exact_count = min(15, args.multiples)
        exact_hits = exact_first_multiples(coefficient, point, exact_count)
        survivors, used = sieve(coefficient, point, args.multiples, primes)
        assert set(exact_hits) <= set(survivors)
        rows.append(dict(shape=shape, coefficient=coefficient, seed=seed, seed_source=source,
                         primes_used=used, exact_count=exact_count, exact_hits=exact_hits,
                         surviving_positive_multipliers=survivors))
    print(json.dumps(dict(parameters=vars(args), shapes_scanned=len(shapes),
                          points_from_denominator_scan=initial_count, rows=rows), indent=2))


if __name__ == '__main__':
    main()
