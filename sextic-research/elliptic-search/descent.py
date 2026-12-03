#!/usr/bin/env python3
"""Local squareclass obstructions for the quartet (3,4,6,8)."""
import itertools
import json
import math

D = 12545
SUPPORT = (3, 5, 13, 193)
PLACES = ((2, 256), (3, 729), (5, 125), (13, 2197), (193, 7189057))


def survives(delta, linear, constant, prime, modulus):
    """Test the quartic with at least one of its two inputs a local unit."""
    cofactor = constant // delta
    if prime > 3:
        assert modulus == prime**3 and D % prime == 0 and (D//prime)%prime
        squares = {s*s % prime for s in range(prime)}
        if delta % prime:
            # If u is a unit reduce modulo p; otherwise divide by p² first.
            return (delta % prime in squares
                    or (cofactor // prime**2) % prime in squares)
        # After dividing by p, vanishing modulo p forces both inputs to be units.
        return any((delta//prime*t**4 + linear//prime*t*t + cofactor//prime) % prime == 0
                   for t in range(1,prime))
    squares = {s*s % modulus for s in range(modulus)}
    for u in range(modulus):
        u2 = u*u % modulus
        if (delta*u2*u2 + linear*u2 + cofactor) % modulus in squares:
            return True
    for v in range(0, modulus, prime):
        v2 = v*v % modulus
        if (delta + linear*v2 + cofactor*v2*v2) % modulus in squares:
            return True
    return False


def squareclasses(linear, constant, signs):
    positive = [math.prod(factors) for size in range(len(SUPPORT)+1)
                for factors in itertools.combinations(SUPPORT, size)]
    surviving = []
    eliminated = {}
    for delta in sorted(sign*t for sign in signs for t in positive):
        assert constant % delta == 0
        for prime, modulus in PLACES:
            if not survives(delta, linear, constant, prime, modulus):
                eliminated[delta] = modulus
                break
        else:
            surviving.append(delta)
    return dict(surviving=surviving, excluded_at_modulus=eliminated)


def order_of_reduction(prime):
    assert 6*D % prime
    return 1+sum((y*y - x**3 + D**3) % prime == 0
                 for x in range(prime) for y in range(prime))


if __name__ == '__main__':
    assert 313625 == 25*D
    original = squareclasses(3*D, 3*D**2, [1])
    isogenous = squareclasses(-6*D, -3*D**2, [-1,1])
    orders = {p:order_of_reduction(p) for p in (7, 17)}
    assert original['surviving'] == [1,3] and isogenous['surviving'] == [-3,1]
    assert orders == {7:4, 17:18}
    print(json.dumps(dict(d=D, original=original, isogenous=isogenous,
                          good_reduction_orders=orders), indent=2))
