# Unrestricted integer search above one million

**Every right-hand base through 1,650,000 is excluded.** The earlier complete prefix covers the first million. For the following 650,000 bases, 130 contiguous journals each contain 5,000 rows. The verifier checks every row and totals the five possible allocations of the exceptional summands at 2, 3 and 7. The ordered decision SHA-256 is `77cbc610045bb0b64d8b23942d95509b56c47e704608ae0eda5f035ba9535c69`. [Counters and row hash](summary-1650000.json)

The decision problem is
\[
F^6=a_1^6+a_2^6+a_3^6+a_4^6+a_5^6,\qquad F,a_i\in\mathbf Z_{>0}.
\]
The algorithms allow repeated summands and impose no shape, size ratio or primitivity restriction on the five inputs. The earlier run through 1,000,000 is recorded in [its summary](../unrestricted-census/census-audit.json). The present calculation extends that local census. The external search reported by Anders Høyer Berg for one against seven sixth powers used nonnegative summands and a right-hand base below 800,000, coprime to 7. It also covers the corresponding reduced five-term problems by adjoining two zeros. The archive continues to list the five-term problem as open. [Contributor's report](https://math.stackexchange.com/a/5153762) · [Equal Sums of Powers search tables](https://powersums.jorisperrenet.com/)

## Coverage and arithmetic

For the CRT partition argument see [the original exhaustive-search proof](../unrestricted-census/exactness.md). Modulo 8, 9 and 7 each sixth power is zero or one. Any divisor 2, 3 or 7 of the right-hand base divides all five summands and can be stripped. At each of these primes precisely one summand remains a unit after normalization. The five set partitions of the three primes give all exceptional-base allocations. Each corresponding base must match the target sixth power modulo every assigned prime's sixth power and must be divisible by every unassigned prime. The remaining 2, 3 or 4 bases are all divisible by 42. Exact CRT progression enumeration and positivity leave a sum of ordinary sixth powers after division by \(42^6\).

The [new code](search.cpp) validates its largest accepted input once at compile time. Unsigned 128-bit powers and sums are safe for all \(F\le 2{,}020{,}590\) because
\[
5(2{,}020{,}590)^6\le 2^{128}-1 < 5(2{,}020{,}591)^6.
\]
Checking by division by five avoids wraparound in the check. The largest CRT period is \(42^6<2^{33}\). Each individual merge inverse and residue increment is reduced modulo a number at most \(7^6\); before reduction their product is less than \(7^{12}<2^{35}\). CRT values and the product of the normalized pair count stay in 64 bits. An individual partition has at most \(F^3<2^{64}\) possible exceptional tuples. Ordinary bases and restored indices fit the unsigned 32-bit type. A completed partition count measures allocated exceptional tuples surviving the positivity cutoff, prior to residue tests. Some imprimitive right-hand sides reduce to the same problem.

For the most populous partition, the mask having only a unit at 2 consists of the positive bases \(x=21\pmod{42}\) with \(x^6\equiv F^6\pmod{64}\). All databases for smaller bounds are prefixes of the same ordered list per right-hand residue mod 64. The new engine computes the corresponding bitsets just once. The earlier final-mask index would rebuild each prefix. Both store the same rows testing the normalized quotient \(\lfloor x^6/42^6\rfloor\).

The second engine also indexes residues of **three** ordinary sixth powers. In a four-term remainder \(S\), its smallest normalized base \(x\) satisfies \(4x^6\le S\); for every screen modulus \(S-x^6\) must be the sum of three sixth-power residues. The added index removes only candidates violating those necessary conditions before the previous exact three-term solver. In each surviving branch the final pair is still recovered by exact 128-bit equality. The two variants can be built from the same source with or without `-DUNFILTERED_FOUR`.

## Checks and replay

The project’s original tests cover planted positive five-term targets in all five partitions, exact 2/3/4-term sums with repetitions, 64-candidate word boundaries, and literal brute force on small actual right-hand bases. Additional [tests](controls.cpp) compare every mask to direct individual-base substitution at heights 1,000,003, 1,050,001 and 2,020,589; compare 390 cached-prefix queries with freshly built prefix indexes; and recover planted targets with a base above 1,028,000 in each of the five partitions. These planted sums exercise the positive code path. The Euler equation requires the target itself to be a sixth power. Both engine variants passed. [Ordinary self-tests](self-test.txt) · [Large tests](controls.txt)

A second Python check uses arbitrary-precision integer arithmetic and direct substitution modulo the prime powers to rebuild the candidate lists. It counted every positive exceptional assignment at 17 chosen right-hand bases by binary search, independently of the C++ CRT merging and bitsets. [Check program](count_controls.py) · [Per-partition counts](count-controls.txt)

For the 250 right-hand bases 999,751–1,000,000 the two new engines and the previous million-base run produce identical decision lines, including all five partition counts. The SHA-256 of those 250 lines with newlines is `91b3eb50734c20aedc0ed6dff302e6f8e31b0e7d3dfb71fbea959a55a805fa43`. [Overlap check](overlap.json)

Run from this directory. Use a fresh directory for production logs when replaying the whole computation; the wrapper resumes existing complete lines and keeps completed 5,000-height segments. The search prints and verifies any equality before returning.

```sh
g++ -std=c++20 -O3 -march=native -DUNFILTERED_FOUR search.cpp -o /tmp/sextic-r14-initial
g++ -std=c++20 -O3 -march=native search.cpp -o /tmp/sextic-r14
/tmp/sextic-r14 --self-test
g++ -std=c++20 -O3 -march=native controls.cpp -o /tmp/sextic-r14-controls
/tmp/sextic-r14-controls
python3 run.py /tmp/sextic-r14-initial 999751 1025000
python3 run.py /tmp/sextic-r14-initial 1025001 1050000
python3 run.py /tmp/sextic-r14 1050001 1075000
python3 run.py /tmp/sextic-r14 1075001 1100000
python3 run.py /tmp/sextic-r14 1100001 1175000
python3 run.py /tmp/sextic-r14 1175001 1250000
python3 run.py /tmp/sextic-r14 1250001 1325000
python3 run.py /tmp/sextic-r14 1325001 1400000
python3 run.py /tmp/sextic-r14 1400001 1500000
python3 run.py /tmp/sextic-r14 1500001 1600000
g++ -std=c++20 -O3 -march=native ../r18-fast-search/search.cpp -o /tmp/r18-fast
python3 run.py /tmp/r18-fast 1600001 1650000
python3 verify.py 1650000
python3 count_controls.py
```
