# Positive triples on the Pythagorean slice

There are 23 positive primitive quadruples $(c,d,e,h)$ satisfying

$$c^6+d^6+e^6=3h^2,\qquad 1\le c\le d\le e\le30{,}000.$$

The list includes $(1,1,1,1)$. The smallest nondiagonal entry is $(5,17,43,45991)$. Two independent exhaustive programs generated the same [full list](points-30000.json).

## Connection to the five-term equation

Suppose two of the five bases are legs $A,B$ of a right triangle whose hypotenuse $F$ is the right-hand base. Expanding $F^6=(A^2+B^2)^3$ gives

$$F^6-A^6-B^6=3(ABF)^2.$$

Divide the other three bases by their common gcd $g$ to get $c,d,e$. Then $h=ABF/g^3$ is rational and satisfies the displayed K3 equation. In lowest terms the square of its denominator divides 3, so $h$ is an integer. Dividing $A,B,F$ by their gcd gives a primitive Pythagorean triangle. If $T$ denotes the product of its three sides, $T/h$ is a positive rational cube.

Conversely, suppose a primitive K3 point and a primitive Pythagorean triangle with sides $a,b,f$ satisfy $abf/h=(u/v)^3$ with positive $u,v$. The five bases $va,vb,uc,ud,ue$ have sixth powers summing to $(vf)^6$. Thus the rational cube condition is sufficient as well as necessary.

## Why the point enumeration is exhaustive

Modulo 4, each odd base contributes 1, and the right-hand side belongs to $\{0,3\}$. Consequently all three bases have the same parity. Modulo 3, each nonmultiple of 3 contributes 1 and the sum is 0. Modulo 7, each nonmultiple of 7 contributes 1 and $3h^2$ belongs to $\{0,3,5,6\}$. The all-divisible alternative contradicts primitivity in each case. Thus each base is individually coprime to 42. The 8,571 such positive bases up to 30,000 yield 104,977,259,446 nondecreasing candidate triples before any more tests.

- [census.cpp](census.cpp) fixes the two smallest bases and represents possible largest bases by bits. For each of 16 primes it removes a base only when the sum of the three sixth powers modulo that prime misses every residue $3r^2$. It checks the gcd and computes the nonnegative integer square root of the sum divided by 3. The floating-point estimate is corrected by exact 128-bit multiplications in both directions. The largest possible sum is at most $3\cdot30000^6<2^{128}$.
- [audit.cpp](audit.cpp) fixes the two largest bases. Its 17 sieve primes are all 5 modulo 6, disjoint from the first program's primes, which are 1 modulo 6. It tests whether three times the sum is a square using GMP arbitrary-precision integer arithmetic. A square root of three times the sum is divisible by 3, so this test is equivalent to the target equation. The [audit output](second-30000.json) is byte-identical to the first output. Its SHA-256 is e643dd85e9037590f359bfa2c7e4b6be88cbf48865124cd4c2e5f57d2eceac47.
- [verify.py](verify.py) recomputes the equations with Python integers, independently enumerates primitive triples through 101 without residue filters, and checks the cube condition on all 811,155 primitive Euclidean parameter pairs $1\le n<m\le2000$ of opposite parity. None of the 23 fibres matched. Synthetic cube classes $h=60$ and $h=1620$ reproduce the shape $(3,4,5)$ with respective scale ratios 1 and $1/3$. [Direct scan](direct-30000.json)

## Reproduction

The two enumerators require C++17 and the second requires GMP. The direct scan uses Python 3 and SymPy.

```sh
g++ -std=c++17 -O3 census.cpp -o /tmp/sextic-k3-census
/tmp/sextic-k3-census 30000 > /tmp/sextic-k3-primary.json
g++ -std=c++17 -O3 audit.cpp -o /tmp/sextic-k3-audit -lgmpxx -lgmp
/tmp/sextic-k3-audit 30000 > /tmp/sextic-k3-audited.json
cmp /tmp/sextic-k3-primary.json /tmp/sextic-k3-audited.json
cmp points-30000.json /tmp/sextic-k3-primary.json
python3 verify.py points-30000.json --euclid-bound 2000
```
