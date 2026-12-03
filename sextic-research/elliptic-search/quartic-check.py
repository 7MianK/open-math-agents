#!/usr/bin/env python3
"""Verify the finite steps of the squareclass-three certificate."""
for prime, expected in ((5, 4), (7, 8)):
    points = [(x, y) for x in range(prime) for y in range(prime)
              if (y*y - x**3 - 3*x*x - 9*x) % prime == 0]
    assert len(points)+1 == expected
    print(f'F_{prime}: {expected} points with the identity')

assert all((w*w+b*b) % 3 for w in range(3) for b in (1,2))
for x, y in ((0,0), (3,9), (3,-9)):
    assert y*y == x**3+3*x*x+9*x
print('Valuation and rational torsion checks passed.')

for prime in (5, 7):
    count = 1+sum((y*y-x**3-x*x-x) % prime == 0
                  for x in range(prime) for y in range(prime))
    assert count == 8
    print(f'Squareclass-one curve over F_{prime}: {count} points')
