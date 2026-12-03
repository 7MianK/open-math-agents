# A direct product search on the multiplicative quartet

For positive rational bases satisfying `AD=BC`, the four bases can be written

```
λur, λus, λvr, λvs
```

where `1≤u≤v`, `1≤r≤s`, both pairs are coprime, and `λ>0` is rational. Permutations of the four bases account for the ordering. Normalize the endpoint ratio to coprime integers `0<e<f`. The original equation on this locus is equivalent to

```
Δ = f⁶−e⁶ = λ⁶ (u⁶+v⁶)(r⁶+s⁶).
```

The two ratios vary independently, equal ratios are permitted, and the search imposes no separate limit on the numerator or denominator of `λ`. The normalized endpoint `f` may be smaller than the primitive target base in the original equation.

**No representation occurred with `v,s≤3500` in either endpoint range below.** Each range includes every positive `e<f` coprime to `f`. There are 3,724,312 possible individual shapes. This result concerns the specified multiplicative quartet. General five-term solutions remain open. A separate descent removes the height bound on the second shape for selected endpoint and first-shape families. [Unrestricted second shape](free-second.md)

| Normalized `f` | Endpoint ratios passing the 2, 3, 7 criteria | Endpoint ratios soluble at every place | Endpoints passing the shape prime-support test | Shape entries probed | Matches on all 20 characters |
|---|---:|---:|---:|---:|---:|
| 1–150,000 | 74,692,798 | 992,111 | 152,913 | 5,147,919 | 0 |
| 1,000,001–1,002,500 | 16,637,526 | 154,934 | 9,043 | 64,286 | 0 |

The columns count ordered endpoint ratios `(f,e)` and individual shape entries as marked. They do not count rational solutions. [Complete census output](extended.txt)

## The local product criterion

For a nonzero rational or local scalar `K`, write `v=vₚ(K)` and `U=p⁻ᵛK`. The following conditions are necessary and sufficient for `K` to be the product of two sums of two nonzero sixth powers over `Qₚ`. Each local sixth-power rescaling can be absorbed in one of the pairs.

| Prime | `v mod 6` | Unit condition |
|---|---|---|
| 2 | 0 | `U≡1 mod 8` |
| 2 | 1 or 2 | `U≡1 or 5 mod 8` |
| 3 | 0 | `U mod 9` lies in `{1,2,4}` |
| 7 | 0 | `U mod 7` lies in `{1,2,4}` |
| 19 | 0 | `U mod 19` lies outside `{10,13,15}` |
| 31 | 0 | `U mod 31` lies outside `{11,13,21,22,26}` |
| Other `p≡3 mod 4` | 0 | Every unit |
| `p≡1 mod 4` | Every valuation | Every unit |

Over the reals precisely the positive nonzero scalars are represented. For the finite places, divide a pair by a common power of `p` so at least one coordinate is a unit. At 2 a primitive sum has valuation zero and unit 1 modulo 8, or valuation one and unit 1 or 5 modulo 8, from odd sixth powers modulo 16. At 3 its valuation is zero and its unit is 1 or 2 modulo 9. All these classes occur. The sixth-power units are exactly 1 modulo 8 at 2 and 1 modulo 9 at 3. Multiplying two such classes gives the first rows.

For `p≡3 mod 4`, the two sixth powers of a primitive pair cannot cancel modulo `p`, since `−1` is a nonsquare. Thus the valuation is zero modulo six. At `p≥7` it suffices to enumerate nonzero classes of sums of sixth powers modulo `p`, then multiply the two value sets. Hensel's lemma in a unit coordinate lifts these classes. The independent residue program enumerates all these primes up to 400. For `p>400` the smooth projective sextic `X⁶+Y⁶=UZ⁶` has genus 10 and at least `p+1−20√p>0` points over the residue field. No such point is at infinity for `p≡3 mod 4`. A smooth point lifts. A zero coordinate, if present, can be perturbed to a nonzero local coordinate while solving in the other unit coordinate. Thus a single primitive sum already represents all unit classes at these primes.

For `p≡1 mod 4`, cyclicity of the residue field's unit group makes `−1` a sixth power. The binary sum has a primitive smooth zero modulo `p`. A nonzero scalar can be multiplied by `p⁶` repeatedly until its valuation is positive, then represented near this zero by Hensel lifting. Rescaling the coordinates back gives the original scalar. A second nonzero pair can be chosen with unit sum one by taking one coordinate sufficiently close to zero and solving for the other.

The smallest everywhere-locally-soluble endpoint `f`, with endpoints ordered by `(f,e)`, occurs at `(109,84)`. Its gap factors as `5²·13·193·2161·9781`. The independent audit enumerates every smaller endpoint and checks this factorization. The criterion proves local solubility and does not provide simultaneous global shapes. [Enumeration and small-range replay](audit.py) · [Audit output](audit.txt)

## Endpoint and denominator restrictions

For coprime endpoints, `gcd(f,42)=1`. If `p` divides `f` for `p=2,3,7`, respectively, then `Δ` is `−1` modulo 8, 9, or 7. Each unit class is forbidden in the table. For odd endpoints the valuation of `f⁶−e⁶` at 2 is `v₂(f−e)+v₂(f+e)≥3`. It must therefore be at least six, which forces `f≡±e mod 32`. When both endpoints are 3-adic units, `v₃(Δ)=1+v₃(f²−e²)`, forcing `f≡±e mod 243`. If both endpoints are 7-adic units, then `f⁶≡e⁶ mod 7⁶`. These conditions make it possible to enumerate all endpoints in each range directly.

Write `λ=a/b` in lowest terms. Every prime divisor of `b` is 1 modulo 4. Indeed `b⁶` divides the integer product `(u⁶+v⁶)(r⁶+s⁶)`. Each primitive factor is a unit at every prime 3 modulo 4, and the valuation of the product at 2 is at most two. The primitive output is the tuple `(aur,aus,avr,avs,be,bf)`. Its four products before scaling have gcd one and `gcd(a,b)=gcd(e,f)=1`. In particular the gcd of the two primitive endpoints is exactly `b`.

## Complete matching and recovery

Each recorded shape sum is factored as `(u²+v²)(u⁴−u²v²+v⁴)`. The endpoint gap is factored as `(f−e)(f+e)(f²−fe+e²)(f²+fe+e²)`. All four endpoint factors fit in unsigned 64-bit arithmetic in the stated ranges. The program uses deterministic 64-bit Miller–Rabin with Pollard–Brent splitting and checks the product of the prime factors against the exact input. A first index records, for each prime, the shapes having valuation nonzero modulo six. Every prime with nonzero gap valuation modulo six must occur in at least one of the two shapes. If such a prime never occurs in the catalogue, the endpoint is excluded. Otherwise it suffices to examine every shape in its smallest required prime bucket. If the gap itself has trivial sixth-power class, the code uses the full catalogue instead.

A second index records 20 multiplicative sixth-power characters, using the first 20 primes `p≡7 mod 12`. For each `p`, strip the full valuation and project the residual unit to `Fₚ*/(Fₚ*)⁶`. The group is cyclic of order six. Character addition represents multiplication of scalars. For each shape examined, subtract its character vector from the gap vector and retrieve all shapes with the resulting vector. The catalogue contains two collisions of complete character vectors between distinct shapes. Both fail exact rational sixth-power testing. All colliding indices are retained. [Collision checks](collision-controls.txt) For every entire match the implementation reduces the exact rational ratio `Δ/((u⁶+v⁶)(r⁶+s⁶))` and tests both numerator and denominator by a GMP integer sixth root. It verifies the resulting primitive six-base identity before outputting a witness.

The planted integer `71,476,452,047,882` equals the product of the shapes `(2,11)` and `(9,13)` times `(7/5)⁶`. The program recovers the rational quartet `126/5,182/5,693/5,1001/5`. The repeated-shape control uses two copies of `(2,11)` with scale `1/5`. Multiplying the first planted target by 11 gives a negative control. These scalars test recovery and do not purport to be sixth-power endpoint gaps. An independently implemented Python census compares every pair of shapes of height at most 14 against every primitive endpoint up to 180 by complete prime exponent vectors, with no character hash and no rare-prime bucket.

Run from this directory with a C++20 compiler, GMP, and Python 3.

```sh
c++ -std=c++20 -O3 -Wall -Wextra search.cpp -lgmpxx -lgmp -o /tmp/segre-product
python3 audit.py /tmp/segre-product
/tmp/segre-product 3500 1 150000 1000001 1002500
```
