"""Verify each final shell obstruction using the full affine plane modulo its prime."""
from functools import lru_cache
from math import comb, gcd
from pathlib import Path
import json
from sympy import factorint, isprime

ROOT = Path(__file__).resolve().parent.parent


def multiply(z, w, ring):
    x, y = z
    u, v = w
    return x*u-y*v, x*v+y*u-(y*v if ring == 'E' else 0)


@lru_cache(None)
def sixths(p, ring):
    # Expand (x+y*theta)^6 by the binomial theorem; scan all nonzero vectors.
    theta = ((1, 0), (0, 1), (-1, 0), (0, -1)) if ring == 'G' else ((1, 0), (0, 1), (-1, -1))
    powers = [[pow(x, j, p) for j in range(7)] for x in range(p)]
    vectors = set()
    for x in range(p):
        for y in range(p):
            if not (x or y):
                continue
            a = b = 0
            for j in range(7):
                k = comb(6, j) * powers[x][6-j] * powers[y][j]
                h, l = theta[j % len(theta)]
                a += k*h
                b += k*l
            vectors.add((a % p, b % p))
    return vectors


def allocations_complete(aris, norm, ring):
    units = ((1, 0), (-1, 0), (0, 1), (0, -1))
    if ring == 'E':
        units += ((1, 1), (-1, -1))
    orbits = set()
    for x, y, _ in aris:
        assert x*x + y*y - (x*y if ring == 'E' else 0) == norm
        assert gcd(x, y) == 1
        orbits.add(min(multiply((x, y), unit, ring) for unit in units))
    if ring == 'G':
        assert len(aris) == len(orbits)
    else:
        assert len(aris) == len(orbits)*6
    split = [p for p in factorint(norm) if p != 2 or ring != 'G']
    assert all(p % (4 if ring == 'G' else 3) == 1 for p in split)
    assert len(orbits) == 2**len(split)


def verify_class(x, y, obstruction, other, ring):
    p, e = obstruction
    assert e == 1 and isprime(p)
    target = {other*pow(a, 6, p) % p for a in range(p)}
    squares = {a*a % p for a in range(p)}
    for direction in sixths(p, ring):
        a, b = multiply((x, y), direction, ring)
        a, b = a % p, b % p
        if a == b == 0:
            continue
        if ring == 'G':
            assert (a**4 - (a*b)**2 + b**4) % p not in target
        elif a in squares and b in squares:
            assert (a+b) % p not in target


def run(label='65k'):
    counts = [0, 0, 0]
    for line in (ROOT / f'joint-{label}.jsonl').open():
        target, rows = json.loads(line)
        if target[0] < 0:
            continue
        counts[0] += 1
        for left, right, gaussian, eisenstein in rows:
            counts[1] += 1
            for ring, classes, norm, other in (
                ('G', gaussian, left, right), ('E', eisenstein, right, left),
            ):
                if all(w for _, _, w in classes):
                    allocations_complete(classes, norm, ring)
                    for x, y, w in classes:
                        verify_class(x, y, w, other, ring)
                    counts[2] += len(classes)
                    break
            else:
                raise AssertionError(target)
    print('targets, factor allocations, individually obstructed ring classes:', counts)
    print('All required obstructions verified on all pairs (x,y) modulo each prime.')


if __name__ == '__main__':
    run()
