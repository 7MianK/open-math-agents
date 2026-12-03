"""Check all finite identities used in the direct signed-tangent obstruction."""
from itertools import product

from sympy import expand, symbols

def binary_sextic(v, a):
    return (v*v+a*a)**2*(v*v-2*a*a)

v, a, w, b = symbols("v a w b")
linear = a**6+b**6+a**4*v**2+b**4*w**2
assert expand(
    (1-linear)**3 + a**6+b**6+v**6+w**6 - 1
    - binary_sextic(v,a) - binary_sextic(w,b) - 3*linear**2 + linear**3
) == 0
primitive = {
    binary_sextic(v,a) % 9 for v,a in product(range(9), repeat=2)
    if v%3 or a%3
}
assert primitive == {1,5,7}
assert {(-x)%9 for x in primitive}.isdisjoint(primitive|{0})
assert {x**6 % 9 for x in range(9)} == {0,1}
print("Primitive binary-sextic residues modulo 9:", sorted(primitive))
print("Disjoint negatives:", sorted(-x % 9 for x in primitive))
print("Exact plane-elimination identity checked.")

# Opposite valuation pattern: F^6=1+2*3^6 is soluble over Q3 by strong Hensel.
f0=1
assert (f0**6-1-2*3**6) % 3**6 == 0
assert (6*f0**5)%3==0 and (6*f0**5)%9!=0
print("Opposite valuation pattern local control at A=1, B=W=3, U=V=0 verified.")
