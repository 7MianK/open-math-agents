# Recovering the sextic equation from rational pairs

For two positive rationals of size at most 4,000 and least common denominator between 2 and 100,000, exactly 22,302 ordered-by-size pairs have integer sixth-power sum. Their sums are all distinct. These pairs give three searches for a five-to-one equality. None produces a solution.

| Search | Coverage |
|---|---|
| Three integer summands and one tabulated rational pair | All assignments of the exceptional bases at 2, 3 and 7, normalized right-hand base through 168,000 |
| One integer summand and two independently tabulated rational pairs | Every right-hand base allowed by their sizes, including differing pair denominators |
| One integer summand and four rational coordinates with common denominator 11 | All exceptional assignments and all right-hand bases, with the height bound 400 specified below. The two pair sums are nonintegral and add to an integer |

## The integer-valued dictionary

Each line of [the sorted table](pairs-4000-100000.tsv) gives \(n,u,v,d\) in that order, with \(u^6+v^6=nd^6\), \(0<u\le v\le4000d\), and \(\gcd(u,v,d)=1\). The least integer is 164,634,913 from \((44/5,117/5)\). The greatest is 7,942,108,806,738,777,860,722 from \((19893/5,19901/5)\). The nonempty denominators are 5, 13, 17, 25, 29, 37, 41, 53, 61, 65 and 97. Three records have denominator 65 and one has denominator 97. The table includes 8,217 pairs with a common factor in their numerators. [Detailed counts](pairs-4000-100000.json) · [Newton and Rouse](https://doi.org/10.4153/S0008439522000157)

Every prime dividing \(d\) divides neither numerator, since otherwise it divides both. It divides a primitive sum of two squares \((u^3)^2+(v^3)^2\) and hence is 1 modulo 4, with 2 excluded since two odd sixth powers have valuation one. Thus \(u\equiv r v\pmod{d^6}\) for a unit sixth root of minus one. Conversely this congruence and \(\gcd(v,d)=1\) suffice. In each finite prime field the search solves the exponent congruence in its cyclic multiplicative group. All roots are simple and lift uniquely through the denominator prime powers. CRT combines them. There are 9,622 admissible denominators and 96,486 roots in total.

For each root use a Gauss-reduced basis of the lattice of the congruence. The determinant of the first basis vector with each vertex of the triangle bounds the coefficient of the second vector. Three exact linear inequalities then give the complete interval of coefficients of the first vector. Diagonal pairs would have \(d^6\mid2\) and hence cannot occur. [Enumeration](pairs.py)

A second calculation asks PARI for the prime-field roots, lifts them one digit at a time and reconstructs the CRT residues with separate complementary moduli. An independent Euclidean floor sum counts points in every triangle. Möbius inversion enforces the denominator condition. Every denominator count agreed. Direct sixth-power residue bucketing for all denominators through 70 at height 700 gave the same 683 pairs. The exact input \((2+i)^{42}\) supplied a lattice point with denominator \(5^7=78125\) in a higher-height control. [Independent arithmetic](audit.py) · [Audit output](audit.json)

**Denominators supported on a single factor are covered without a denominator limit.** Remove the common numerator factor to obtain coprime \(U,V\). Then \(L=U^2+V^2\) and \(D=U^4-U^2V^2+V^4\) are coprime, and \(d^6\mid LD\). If \(d^6\mid L\), then \(d^4\le2\cdot4000^2\). If \(d^6\mid D\), every prime dividing \(D\) is 1 modulo 12 since \(U/V\) has order twelve modulo that prime. Also \(D\) is nonsquare for a distinct positive pair. Consequently \(D/d^6\ge13\), and \(d\le\lfloor4000^2/\sqrt{13}\rfloor=4437601\). For those possible denominators above 100,000 the quartic root condition gave 845,004 lattices at 103,986 denominators and no additional pair. In particular the original table includes every possible prime-power denominator at the stated height. [Proof of the nonsquare lemma](../r13-free-pair/rank.md) · [Extended search](pure.py) · [Counts](pure.json)

## Three integer summands

Normalize the positive integers \(F,A,B,C\) to joint gcd one. For a hypothetical identity there is exactly one unit among all five summands at each of 2, 3 and 7, and \(F\) is a unit there. Sixth powers of units are 1 modulo 8, 9 and 7, respectively. For this search the remaining rational summands are \(Pu/d,Pv/d\), where \(P\) is the product of those primes whose unique exceptional summand is in the integer triple and \((n,u,v,d)\) is a dictionary row. At any assigned prime the unique unit in the triple has sixth power congruent to \(F^6\pmod{p^6}\). At the other primes all three integer summands are divisible by \(p\). With \(Q=42/P\) this gives the additional compatibility \(F^6\equiv P^6n\pmod{Q^6}\).

The complete congruence wheels list every possible integer base. For full assignment the search filters the low bits of \(\lfloor F^6/64\rfloor-\sum\lfloor A_i^6/64\rfloor\) against those of \(42^6n/64\). In any valid assignment the other two named bases are even and the unique odd base has the same sixth-power residue modulo 64 as \(F\). For incomplete assignments the dictionary is first bucketed by the displayed congruence. The search can solve for the final integer sixth power after selecting a dictionary row, or enumerate that base and query the dictionary. Every proposed match is tested in exact 128-bit arithmetic and for the original joint gcd. When the unit at 2 belongs to the pair, all three named bases are even and the floor subtraction still holds. Seven planted totals cover every nonempty set of missing primes. The separate full-assignment control recovers the expected Newton–Rouse pair alongside 1316, 4155 and 1806. [Full assignment](match.cpp) · [Other assignments](allmasks.cpp) · [Control inputs](unrestricted-control-input.txt)

## Two independent pairs and a single integer base

For each prime assign the unique unit to the singleton \(A\), the first pair or the second pair. Write \(Q_i\) for the product assigned to pair \(i\), and \(P_i=42/Q_i\). Then the target equality is
\[
 F^6-A^6=P_1^6n_1+P_2^6n_2,\qquad F^6\equiv P_i^6n_i\pmod{Q_i^6}.
\]
There are 14 assignments after swapping the pairs. All positive \(F>A\) with \(F\) a unit at 2, 3 and 7 are included. The search allows a common factor of \(F,A\). Each pair independently uses any table row.

Put \(S_{\max}=(P_1^6+P_2^6)\max(n)\). The adjacent-power inequality \(F^6-(F-1)^6\le S_{\max}\) gives a finite limit in every branch. The largest limit is 1,707,899. For fixed \(F\), the two congruences select candidate rows. Their extreme sums bound \(g=F-A\) by \(S_{\min}/(6F^5)\le g\le S_{\max}/F^5\). The program enumerates either those integer bases in the gap interval and the smaller pair bucket, or both pair buckets followed by an exact sixth-power lookup. Every equality uses the full integer values. All 14 planted assignments were recovered, seven with different pair denominators. The exact artificial totals are recorded separately from the search. [Algorithm](two_pairs.cpp) · [Bounds and results](two-pairs.log) · [Controls](two-control-input.txt)

## Cancellation at denominator eleven

At 11 an integral sum of two rational sixth powers forces both entries to be 11-adic integers. Four fractional entries can have an integral total. Use positive numerator pairs \((u,v),(w,z)\) with entries at most \(400\cdot 11\), and the four bases \(P_1(u,v)/11,P_2(w,z)/11\). The search requires both pair sums to be nonintegral. It enumerates all 14 exceptional assignments, with no gcd restriction on the integer pair \(F,A\) beyond the unit condition on \(F\). Bucket the numerator pairs by their unscaled sixth-power sum modulo \(11^6\). A residue \(k\ne0\) from the first pair requires exactly \(-k(P_1/P_2)^6\) modulo \(11^6\) for the second. At every prime assigned to a pair exactly one numerator in it is a unit.

The right-hand bound becomes \(S_{\max}=2( P_1^6+P_2^6)400^6\). There are 2,101,355 branch-indexed integer differences and 161,344,088 compatible four-base candidates. None yields the required equality. The largest permitted integer base \(F\) is 108,431. Two planted nonintegral-pair totals were recovered. For example, with a common scale 42 the sixth powers of numerators 18, 25, 36 and 111 add to a multiple of \(11^6\), even though neither numerator pair has that property. [Search](common11.cpp) · [Counts](common11.log) · [Recovered controls](common11.txt)

## Reproduction

Use Python 3, SymPy, PARI/GP and a C++17 compiler. Run the shell script from this directory. The optional final command reruns the complete pure-factor denominator extension. The TSV files use no header and sort by their integer sum. [Reproduction script](replay.sh) · [Exact control verifier](verify.py) · [Verified summary](verified.json)

~~~sh
bash replay.sh
python pure.py
~~~
