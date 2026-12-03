# Independent audit of the cubic-seed census

For $A^3+B^3+C^3=F^3$ with positive bases with common gcd 1 and $F\le 10^6$, no two rational sixth powers complete the three sixth powers $A^6,B^6,C^6$ to $F^6$. Here the height bound is on the primitive integer representative of the cubic identity. The other two bases can have arbitrary rational denominators.

## Why the preliminary filters are necessary

At $p=2,3,7$, divide a sum of two nonzero rational sixth powers by $p^{6m}$, where $m$ is the smaller of the valuations of the two bases. At least one normalized base is a unit. Modulo $8,9,7$, respectively, every unit sixth power is 1 and every nonunit sixth power is 0. Thus the normalized sum is 1 or 2 modulo the relevant modulus. Its valuation is at most one above $6m$. If its value is an integer, $m\ge0$. The same conclusion holds if one base vanishes and the other does not.

The residual $F^6-A^6-B^6-C^6$ is a positive integer. Thus all five hypothetical bases are integral locally at 2, 3 and 7. At least one of the first three bases is a unit at each of those primes by primitivity. Modulo 8, 9 and 7 as above, the complete sum equals the number of unit bases, between 1 and 5. Since $F^6$ is 0 or 1 at the respective modulus, exactly one of the five is a unit, and $F$ is a unit too. In particular both extra bases are divisible by $p$ locally, so $F^6\equiv U^6\bmod p^6$ for the unique unit seed entry $U$.

## Gap enumeration and divisor recovery

Take $u$ to be the unique seed unit at 7, and write the other two seed bases as $7x,7y$. The cubic identity gives $F^3\equiv u^3\bmod 343$. Since $7^6\mid(F^3-u^3)(F^3+u^3)$ and $7\nmid F^3+u^3$, it follows that $7^6\mid F^3-u^3$.

Set $g=F-u>0$. If $7\mid g$, then $7\nmid 3F(F-g)+g^2$, the other factor in $F^3-u^3$. Hence $7^6\mid g$. If $7\nmid g$, then $r=F/g\bmod 7^6$ must solve $3r^2-3r+1=0\bmod 7^6$. A direct pass over this finite ring gets both roots. The [C++ enumeration](independent.cpp) enumerates all such gaps and targets within the bound.

For each admissible pair $F,u$, let $K=(F^3-u^3)/343=x^3+y^3$. The sum $s=x+y$ divides $K$, with $s\le2\lfloor(F-1)/7\rfloor$. The two factors $g$ and $3F(F-g)+g^2$ give the factorization of $K$ up to the largest prime needed for these divisors. For every possible $s$, the identity
$$
  3(x-y)^2=4K/s-s^2
$$
recovers the unordered pair by an integer square test and a parity test. This directly reconstructs the two bases and does not build the original pair-sum hash table.

The 64 distinct primitive outputs match the recorded census after sorting the three bases. The largest magnitudes in this calculation are below $2^{63}$; the square tests use an integer-corrected square root.

## Exclusion of every candidate

The verifier computes the normalized residual directly from the cubic identity,
$$
 R=\frac{2((AB)^3+(AC)^3+(BC)^3)}{42^6}.
$$
The preceding necessary conditions ensure it is an integer, and dividing by $42^6$ preserves representability as two rational sixth powers. For each of $p=2,3,7$, remove from $R$ its largest rational sixth-power factor supported at $p$, i.e. the factor $p^{6\lfloor v_p(R)/6\rfloor}$. The remainder must be 1 or 2 modulo $8,9,7$, respectively, by the same normalization argument. The successive tests exclude 46, 14 and 4 candidates. In particular the two rows originally excluded by 1103 and 1284551 both have $R\equiv4\bmod7$. The [Python verifier](verify.py) also checks those two alternative prime obstructions by trial primality and exact valuations. [Recorded output](result.txt)

From this directory, reproduce the audit using a C++17 compiler and Python 3.

~~~sh
c++ -std=c++17 -O3 independent.cpp -o /tmp/cubic-gap-audit
/tmp/cubic-gap-audit 1000000 > /tmp/cubic-gap-audit.txt
python3 verify.py /tmp/cubic-gap-audit.txt
~~~
