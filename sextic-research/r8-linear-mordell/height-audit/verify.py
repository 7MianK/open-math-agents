"""Pure integer/rational verification for the quartic-to-elliptic height bound."""
from fractions import Fraction as F
from math import gcd, isqrt
import json


def cubic(x):return x**3+48*x*x+279*x

def dup(x,z):return (x*x-279*z*z)**2,4*x*z*(x*x+48*x*z+279*z*z)

# Each displayed identity has degree at most six; seven distinct arguments
# give exact polynomial identity verification over the rationals.
for t in range(-3,4):
    f,g=dup(t,1)
    u=-4*(t*t+32*t-396);v=t**3-16*t*t-465*t+8928
    assert u*f+v*g==123300144
    assert (t+16)**3-489*(t+16)+3728==cubic(t)
    assert cubic(3*t*t)==27*t*t*(t**4+16*t*t+31)
# Verify the homogeneous identity for the pair via B=1; degree four.
for a in range(5):
    b=1;h=a+b;r=a-b
    q=6*(a**4+b**4)+15*a*b*(a*a+b*b)+20*a*a*b*b
    assert 8*q==r**4+16*r*r*h*h+31*h**4

# Elementary two-isogeny descent modulo small prime powers. At least one
# coordinate is a unit, so scale that coordinate to 1 modulo the modulus.
obstructions={}
for a,b,table in [(48,279,{-1:27,-3:9,-31:27,-93:9}),
                  (-96,1188,{2:32,3:16,6:16,11:16,22:16,66:32})]:
    for d,m in table.items():
        sq={k*k%m for k in range(m)}
        for x in range(m):
            assert (d+a*x*x+(b//d)*x**4)%m not in sq
            assert (d*x**4+a*x*x+b//d)%m not in sq
    obstructions[str((a,b))]=table
assert 48*48-4*279==1188==36*33
assert 279==9*31
assert cubic(3)==36**2 and cubic(0)==0

# Duplication upper bound and both archimedean lower-bound regimes.
assert max((1+279)**2,4*(1+48+279)) < 2**17
assert 123300144 < 2**27
assert (1-F(279,32**2))**2 > F(1,2)
assert 197==48*14-14**2-279 and F(4*197,20**3)>F(1,16)
coords=[];x,z=3,1
for _ in range(4):
    x,z=dup(x,z);common=gcd(x,z);x//=common;z//=common
    coords.append(dict(n=2**(len(coords)+1),numerator=x,denominator=z,bits=max(x,z).bit_length(),removed_gcd=common))
assert coords[-1]['bits']==476

# Complete finite-height saturation check. For integral coefficients the
# denominator of a negative-valuation x is a square by the curve equation.
low=set()
for v in range(1,isqrt(2047)+1):
    for u in range(-2047,2048):
        if gcd(u,v)!=1:continue
        rhs=u*(u*u+48*u*v*v+279*v**4)
        if rhs>=0 and isqrt(rhs)**2==rhs:low.add(F(u,v*v))
P=F(3);doubled=F(*dup(3,1))
assert low=={F(0),P,F(279)/P,doubled,F(279)/doubled}
# Uniform lower estimate for arbitrary real x gives h(R)<11 for all
# rational division points of index >=2, and for every torsion point.
canon_upper=(476+F(17,3))/256
assert canon_upper/4+F(31,3)<11
canon_lower=(475-F(30,3))/256
assert canon_lower==F(465,256)
n=456191
h_lower=n*n*canon_lower-F(17,3)
log2F=(h_lower-2)/2
log10F=log2F*F(3,10)
assert log2F==F(290313768725107,1536)
assert log10F==F(290313768725107,5120)
assert int(log10F)==56701907954 and 2**10>10**3
print(json.dumps(dict(duplication=coords,local_two_isogeny=obstructions,
                      x_with_height_at_most_2047=[str(x) for x in sorted(low)],
                      canonical_height_lower_bits=str(canon_lower),
                      canonical_height_upper_bits=str(canon_upper),
                      multiplier_lower=n,log2F_strict_lower=str(log2F),
                      decimal_exponent=int(log10F)),indent=2))
