# Two repeated pairs with unbounded rational scale

Suppose $F^6=2A^6+2B^6+E^6$ with all five summands positive. Then **$F/\gcd(F,E)>200{,}000{,}000$** for integer solutions. Equivalently, normalize $F,E$ to coprime positive integers and allow $A,B$ to be any positive rationals. No solution then has $F\le200{,}000{,}000$. This includes the possibility $A=B$. It is a restriction on the repeated-pair case of the original problem.

| Stage | $1\le F\le50{,}000{,}000$ | $50{,}000{,}001\le F\le200{,}000{,}000$ |
|---|---:|---:|
| Eligible endpoint pairs before primitivity | 4,284,458 | 64,295,744 |
| Coprime endpoint pairs | 4,024,673 | 60,066,464 |
| Surviving small local screens | 513 | 6,662 |
| Everywhere locally soluble | 58 | 657 |
| Surviving the first Gaussian descent | 5 | 15 |
| Factor assignments passed to the final descent | 2 | 3 |
| Surviving assignments | 0 | 0 |

All 715 locally soluble sixth-power-free residuals are distinct and none is 1 or 2. All five terminal assignments were ruled out using explicit finite-field calculations; independent verifiers rechecked each one. [Counts and hashes](fingerprints.json) · [Independent certificate replay](crosscheck.txt)

## Endpoint normalization

Let $A,B$ now denote rationals after division by $\gcd(F,E)$. For coprime positive $u,v$, the valuations of $2(u^6+v^6)$ are at most 2 at 2 and zero at 3 and 7. Since $2A^6+2B^6$ is integral, the common rational scale of the primitive pair $(u,v)$ is integral at 2, 3, 7. Modulo 8, 9 or 7 all five summand powers are 0 or 1. If the normalized $F$ were a nonunit then $E$ and all other inputs would be nonunits, contrary to $\gcd(F,E)=1$. Exactly one of the five inputs is a unit, and a repeated base would give two units. Thus $E$ is the only unit at each of these three places, and $A,B$ are locally divisible by 42. In particular
$$
n=\frac{F^6-E^6}{2\cdot42^6}
$$
is a positive integer and must be a sum of two positive rational sixth powers. Conversely any such representation $(x,y)$ gives the required repeated bases $42x,42y$.

## Complete enumeration

Let $M=2\cdot42^6=128\cdot729\cdot117649$. There are 144 sixth roots of unity modulo $M$. For each root $r$, Gauss-reduce the two-dimensional integral lattice $E\equiv rF\pmod M$, then enumerate all vectors in the triangle $0<E<F$ with the specified bounds. Determinants with the triangle vertices bound one lattice coefficient. Three integer inequalities bound the other coefficient. The CRT indexing and bounds use signed 128-bit arithmetic; the sixth powers and valuations use GMP integers. Each eligible pair belongs to a unique root. [Generator](generate.cpp)

The independent verifier counts the entire triangle before the gcd test using the difference of floor sums for $rF/M$ and $(r-1)F/M$, and inclusion-exclusion on $2,3,7$. It checks every recorded target's exact endpoint equality, prime factors and primitivity. The 50-million count also agrees with the earlier integer-only enumeration. [Verifier](audit.py) · [Counts](audit.txt)

For factorization use $(F-E)(F+E)(F^2-FE+E^2)(F^2+FE+E^2)$ and subtract the known prime exponents of $M$. PARI certifies all primes. The remaining steps use the [complete free-pair descent](../r13-free-pair/README.md), including the square-quartic exception, both ramified primes, and all Eisenstein units. The same arithmetic code recovers the true descent labels of the known rational pair $(44/5,117/5)$ and three integer controls. The second verifier checks norm representatives, complete allocations and their modular certificates using independent formulas. [Driver](descend.py) · [Independent replay](crosscheck.py)

Run in a writable checkout with C++17, GMP, Python 3, SymPy and PARI/GP:

~~~sh
g++ -O3 -std=c++17 generate.cpp -lgmpxx -lgmp -o /tmp/repeated-sextic
/tmp/repeated-sextic 1 50000000 > targets-50m.txt 2> count-50m.txt
/tmp/repeated-sextic 50000001 200000000 > targets-200m.txt 2> count-200m.txt
python3 descend.py 50m
python3 descend.py 200m
python3 audit.py 50m 200m
python3 crosscheck.py 50m 200m
~~~
