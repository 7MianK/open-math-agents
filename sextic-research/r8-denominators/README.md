# Common denominators for the first two-linear seed

Let \((F,A,B)=(310385,235298,75087)\) and
\[
N=(F^6-A^6-B^6)/42^6=131944506981915861938433.
\]
For this fixed \(N\), there are no positive rational \(u,v,w\) satisfying \(u^6+v^6+w^6=N\) whose reduced common denominator is at most 1024. Write \((u,v,w)=(x/d,y/d,z/d)\) with \(0<x\le y\le z\) and \(\gcd(x,y,z,d)=1\). Among the 1024 denominators, 752 have a local obstruction and the other 272 were searched. The largest-coordinate sieve retained 799,783 candidates. The middle-coordinate sieve retained zero. This is a finite result for one of the 437 locally soluble seeds. The existence of a solution at a larger denominator remains open. [Combined counts and digest](coverage.json)

## Search and exactness

* If a prime \(p\mid d\) is one of 2, 3, 7, 31, 67, 79, 139 or 223, then \(x^6+y^6+z^6=Nd^6\) forces all three coordinates to be divisible by \(p\), contradicting primitivity. For 2 and 3, use unit sixth powers modulo 8 and 9: the number of unit coordinates must be zero. For each of the other six primes, no projective triple modulo \(p\) has zero sixth-power sum. `verify.py` checks this by direct residue enumeration.
* For each remaining denominator put \(T=Nd^6\). Sorted positive solutions satisfy \(3z^6\ge T\), \(z^6<T\). After choosing \(z\) and setting \(t=T-z^6\), one must have \(2y^6\ge t\), \(y^6<t\), and \(y\le z\). The integer root cutoffs use exact comparisons; floating point supplies only an initial guess. Target and remainder arithmetic use unsigned 128-bit integers with explicit headroom or GMP integers.
* For every modulus \(m\) store all sixth powers and, for the outer sieve, their complete two-fold sumset. A position \(j\) is a valid largest-base residue only if \(T-j^6\) lies in the sumset modulo \(m\). The inner sieve analogously tests whether \(t-j^6\) is one sixth power. Precomputed 64-position windows are intersected across moduli. Windows begin at the exact lower bound and clip their last partial word, so no boundary or equal-coordinate case is lost. Two inner modulus pairs are combined into CRT wheels, 247 = 13·19 and 217 = 7·31. Since each pair is coprime, membership in the sixth-power residues for either wheel is equivalent to membership at both of its factors. For any remaining \(y\) the program checks \(t-y^6=x^6\) in exact integers and verifies primitivity. [Search code](search.cpp)

## Controls and replay

The solver recovered all twelve planted primitive rational triples at their specified reduced denominator. Seven controls have all three coordinates nonintegral. For example, \((55^6+857^6+976^6)/17^6=52223218050\). A coprime scaling of its numerators exercises the GMP branch. Four other controls were constructed from \(y+iz=(a+bi)^6\), which gives \(y^2+z^2=(a^2+b^2)^6\mid y^6+z^6\). Nine complete denominator rows between 17 and 47 also matched the prior independent Python bitset implementation, including the counts in both sieve stages. [Control generation](generate.py) · [Recovered controls](controls.out) · [Independent replay](crosscheck.json)

From this directory, use a C++20 compiler, GMP with its C++ bindings, and Python 3.

```sh
g++ -O3 -std=c++20 -march=native -Wall -Wextra search.cpp -lgmpxx -lgmp -o search
python3 generate.py --controls | ./search
python3 run.py 1 16
python3 run.py 17 256
python3 run.py 257 600
python3 run.py 601 1024
python3 verify.py
```

The first block containing new denominators (17–256) took approximately 1.4 seconds on one worker. A sample of 991–1013 took 4.17 seconds before the range was extended; the contiguous 601–1024 block took 45.06 seconds. [17–256](summary-17-256.json) · [257–600](summary-257-600.json) · [601–1024](summary-601-1024.json)
