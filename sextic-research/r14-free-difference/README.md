# Four bounded sixth powers as a rational difference

There is no identity
$$U^6-V^6=d^6(a^6+b^6+c^6+e^6)$$
with positive integers $V<U$, $\gcd(U,V,d)=1$, and positive $a,b,c,e\le H$ in any row of the table. Repeated bases and common factors among $a,b,c,e$ are included.

| $H$ | Reduced denominator $d$ | Lattices | Bounded differences | After modular sieves | Exact four-power hits |
|---:|---|---:|---:|---:|---:|
| 1,000 | 1–100,000 | 9,843,633 | 1,041,633 | 12,299 | 0 |
| 1,000 | 100,001–130,000 and $6\mid d$ | 1,911,120 | 0 | 0 | 0 |
| 10,000 | 120–5,000 | 264,182 | 64 | 5 | 0 |
| 30,000 | 240–5,000 | 261,042 | 88 | 4 | 0 |

**For $H=1000$ there is also a denominator-unbounded exclusion.** Assign each prime power of $d$ to the cyclotomic factor of $U^6-V^6$ carrying its large valuation. If the total degree of the factors used is at most three, the first two rows suffice for all $d$. This includes every prime power. If $d$ has exactly two prime divisors, the only case outside the theorem requires two primes $1\bmod6$ landing in the two different quadratic factors. [Proof and precise assignment](support.md)

The search requires no linear relation between the bases. In the last row the largest surviving numerator before exact recovery was $U=13,198,127$, with $V=10,939,442$ and $d=357$. All four residuals were tested for four positive sixth powers of bases up to 30,000. [Candidates](full-h30000.txt) · [Difference census](full-h30000.json) · [Recovery counts](recovered-full-h30000.txt)

The first row permits arbitrary common factors among the four bounded bases. It contains 4,075 additional modular survivors relative to the preliminary scan requiring the four bases to be jointly primitive at $2,3,7$. The table uses the full scans throughout. The extra denominator interval for the degree-three theorem contains no bounded integral difference even before testing the number of sixth powers. [First-row census](full-h1000.json) · [Exact recovery](recovered-full-h1000.txt) · [Additional denominators](full-degree3.json)

For an arbitrary primitive integer five-versus-one identity, any one of the five summands can be chosen as $V$. Taking $d$ as the gcd of the other four summands, before their powers are taken, puts it in the displayed normalization. The reported ranges bound the four other bases after dividing by this gcd. The general existence question remains open.

## Reproduction

Python 3 and a C++17 compiler suffice. The full difference generator enumerates sixth roots modulo $d^6$, triangular regions in Gauss-reduced lattices, and exact numerators. The independent four-power program matches pair sums with unsigned 128-bit integers. Its control suite checks 1,000 genuine positive targets and 3,998 negative targets against all four-base multisets with bases at most 11. [Derivation and test design](enumeration.md) · [Control results](controls.json)

~~~sh
g++ -std=c++17 -O3 -Wall -Wextra recover.cpp -o /tmp/sextic-free-recover
python check.py /tmp/sextic-free-recover
python support.py
python differences.py 1000 1 100000 /tmp/free-1000.txt --full
/tmp/sextic-free-recover 1000 /tmp/free-1000.txt
python differences.py 1000 100001 130000 /tmp/free-degree3.txt --full --divisible 6
/tmp/sextic-free-recover 1000 /tmp/free-degree3.txt
python differences.py 10000 120 5000 /tmp/free-10000.txt --full
/tmp/sextic-free-recover 10000 /tmp/free-10000.txt
python differences.py 30000 240 5000 /tmp/free-30000.txt --full
/tmp/sextic-free-recover 30000 /tmp/free-30000.txt
~~~
