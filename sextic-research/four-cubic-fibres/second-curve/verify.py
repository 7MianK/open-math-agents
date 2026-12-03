"""Exact finite checks for the mod-2 Mordell-Weil sieve of the (2,9,16) shape."""
from fractions import Fraction

shape = (2, 9, 16)
u, v, w = shape
s = sum(z**3 for z in shape)
pair_sum = (u*v)**3 + (u*w)**3 + (v*w)**3
a, b = 2*s, 2*pair_sum
coefficient = a**2 * b
assert (s, pair_sum, coefficient) == (4833, 3024584, 565183178745408)
assert coefficient % 29 == 0 and coefficient % 29**2 != 0

def group_points(prime):
    return {None} | {(x, y) for x in range(prime) for y in range(prime)
                     if (y*y - x**3 - coefficient) % prime == 0}

def double(point, prime):
    if point is None or point[1] == 0:
        return None
    x, y = point
    slope = 3*x*x * pow(2*y, -1, prime) % prime
    x2 = (slope*slope - 2*x) % prime
    return (x2, (slope*(x - x2) - y) % prime)

def residues(power, prime):
    return {pow(i, power, prime) for i in range(prime)}

def reduction(q, prime):
    return q.numerator * pow(q.denominator, -1, prime) % prime

point = (Fraction(606610786546502208, 7742846064409),
         Fraction(696831876894997375920711288, 21545220230286290173))
assert point[1]**2 == point[0]**3 + coefficient
assert tuple(reduction(q, 7) for q in point) == (2, 0)

# Both reductions are good.
assert all(6*coefficient % prime for prime in [7, 19])
f7 = group_points(7)
assert f7 == {None, (1, 0), (2, 0), (4, 0)}
assert {double(q, 7) for q in f7} == {None}
assert (2, 0) in f7
cubes7 = residues(3, 7)
assert {(x + s) % 7 for x in cubes7}.isdisjoint(cubes7)

# A pole of U at 19 would force a to be a cube mod 19. Integral U
# reducing to zero would force b to be a sixth power mod 19.
assert a % 19 == 14 and a % 19 not in residues(3, 19)
assert b % 19 == 5 and b % 19 not in residues(6, 19)
f19 = group_points(19)
assert len(f19) == 12
assert {double(q, 19) for q in f19} == {None, (0, 7), (0, 12)}

# Planted finite points also verify the exact point map before reduction.
U, E, F = Fraction(2), Fraction(2), Fraction(3)
s0 = F**3 - U**3
b0 = E**6 - 2*s0*U**3
X, Y = 2*s0*U, 2*s0*E**3
assert Y**2 == X**3 + (2*s0)**2*b0

print('Shape (2,9,16), S=4833, P=3024584, Y²=X³+565183178745408.')
print('Known rational point reduces to (2,0) mod 7. E(F7) has order 4 and double subgroup {O}.')
print('No affine first-equation residue mod 7. The putative point is a rational double.')
print('Mod 19 a=14 is not a cube and b=5 is not a sixth power. X must be nonzero.')
print('E(F19) has order 12 and double subgroup {O,(0,7),(0,12)}. Contradiction.')
