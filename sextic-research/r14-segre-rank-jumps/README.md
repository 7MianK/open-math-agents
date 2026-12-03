# Specializations with two independent points

For each of the following two triples the Segre genus-ten curve is everywhere locally soluble. Its diagonal-cubic quotient has two explicitly independent rational points. Combinations of the two generators give positive rational cubic points in the required 3-adic square classes. A separate finite Mordell–Weil sieve excludes **every** combination of the two generators, including 3-torsion translations, as a source of two global squares.

| A,B,F | cube-free k | positive lift in both local square classes at 3 | modulus for complete subgroup exclusion | good primes |
|---|---:|---|---:|---|
| 126,252,271 | 8840791369519265 | 4P+6Q | 24 | 11,17,23,31,37,43 |
| 42,168,877 | 1863983474654591300537 | 4P−6Q | 4 | 11,23,31 |

Here the global upper bound on Mordell–Weil rank is left open. The subgroup exclusion covers arbitrary integer multiples. The known rank is at least two. Independent descents on the source curves subsequently excluded both specializations with arbitrary rational coordinates. The [pure-cubic field certificates](../pure-cubic/certificate/README.md) and the [second quadratic-field certificate](../r14-second-quadratic/README.md) use different equations from the subgroup sieve here.

## The maps

Put S=A⁶+B⁶, T=F⁶−S, ST=kc³ with k positive and cube-free. Let X=F²U. On the affine plane cubic X³+SW³=T define

    x=4kcW/X²,         y=4k(T+SW³)/X³.

These satisfy y²=x³+16k². The marked point (U,W)=(1,−1) maps to P. For any finite quotient point away from x=0, test whether X³=8kT/(y+4k) has a rational cube root, and recover W=xX²/(4kc), U=X/F². The code instead takes a rational cube root of (T/S)(y−4k)/(y+4k) for W and then of T−SW³ for X. It rechecks both the plane cubic and the forward map exactly. A positive square lift yields the five bases A,B,F√U,A√W,B√W. Scaling clears denominators.

To obtain the Jacobian model E⁻ requested for this family, write b=16k². The standard 3-isogeny (x,y)↦((x³+4b)/x², y(x³−8b)/x³) maps to y²=x³−432k². Scaling x and y by (c/F⁴)² and (c/F⁴)³, respectively, yields the coefficient −432s²(1−s)² with s=S/F⁶. An isogeny preserves rational linear independence in the free part.

## The independent points

In each case P is the marked image, and Q comes from an explicitly split 3-cover a m³+b n³=h l³, abh=k. The point is (−4abmn/l²,4ab(am³−bn³)/l³). The two identities are

    5·3881159³ + 23141·226049³ = 76408032233·1942³
    17·(−7507756)³ + 853·11462599³ = 128541719512764037·215³.

Coordinates of P,Q and their images on the negative-constant Jacobians are in [the first record](viable-jumps.json) and [the second record](breadth1000/viable-jumps.json). In each case the reductions of P,Q have quadratic-character rows (0,1) and (1,1) at 7 and 11. Here the Kummer character of a point is the square class of x−t for a root t of x³+16k² modulo p, with derivative 3t² at the corresponding 2-torsion point. This is a homomorphism on the finite elliptic curve. Independent rows show independence in E(Q)/2, and 16k² is not a rational cube, so E(Q)[2] is trivial. This proves rank at least two, without assumptions on analytic ranks.

The exact positive fractions on the plane cubic, together with the combination giving them, are in [the first lift](positive-direction.json) and [the second lift](breadth1000/positive-direction.json). For each, positivity, the inverse map, and the even 3-adic valuations and square unit residues are verified with integer arithmetic after a p-adic search identifies the short combination. This directly demonstrates why the marked tangent branch alone misses relevant rational points.

## Everywhere-local certification of the square fibres

The smooth plane sextic is X⁶+SW⁶=TZ⁶, where on the chart Z=1 the new X is a prospective square root of the former cubic coordinate F²U. It has positive real points. Each of the two [certificates](local-certificate.json) [for the two seeds](breadth1000/local-certificate.json) records an explicit smooth point at every good prime below 401 and factors of both coefficients (primality checked with PARI isprime). Hensel gives a lift at each good prime. At all odd primes p>3 dividing S, fix W=0,Z=1 and take X≡F mod p. At 2 and 3, T/F⁶ is a unit congruent to 1 modulo 8 and 9 respectively and hence a sixth power in the local field. At every prime dividing T in these two examples, p≡1 mod 4 and S≡F⁶ mod p. Taking Z=0,W=1,X≡F√(−1) mod p gives a smooth point. For p≥401 of good reduction the Weil bound p+1−20√p>0 finishes the check. In smooth local neighborhoods of points on a coordinate line one can also choose all coordinates nonzero.

## The finite all-height sieve

For a good prime p not dividing FST and a point [X:W:Z] on X⁶+SW⁶=TZ⁶ the reduced quotient coordinates, when X≠0, are

    x=4kcW²Z²/X⁴,       y=4k(TZ⁶+SW⁶)/X⁶.

The three boundary images are the point at infinity for X=0, (0,4k) for W=0, and (0,−4k) for Z=0. Enumerate the chart Z=1 and the permitted points at infinity to form the complete image Yp. Let n=|E(Fp)|, m=gcd(n,M). For a global point iP+jQ+lH with H=(0,4k), multiplication by n/m ensures the local condition depends only on i,j mod M and l mod 3. Every square lift must survive

    [n/m](iP+jQ+lH) ∈ [n/m]Yp.

The cumulative counts for M=24 on the first triple are 1728→576→480→156→84→8→0. For M=4 on the second they are 48→12→6→0. In particular, the exclusions apply to whole cosets of M·E(Q): any larger Mordell–Weil group with the same images modulo the stated M is also completely excluded. If the rank on the second example is two, independence modulo 2 already proves this for M=4 (all odd torsion is 4-divisible). [Sieve code](compact_sieve.py) · [first results](compact-sieve.json) · [second results](breadth1000/compact-sieve.json)

A positive control chooses (X,W,Z)=(11,7,13), S=2301857, T=56106. Its known point survives at all 44 tested good primes through 199. Its reductions exercise all three exceptional coordinate charts, at p=11,7,13 respectively. [Control](positive_control.py)

## Search coverage and reproduction

A broad constructive pass enumerated congruence-selected primitive triples with F≤1200. For F>170 the primitive ratio A:B was bounded by max(A,B)/gcd(A,B)≤4. Necessary factors-of-T and small local conditions retained 1227 triples. The diagonal-cubic search separated prime powers of k into three pairwise coprime coefficients, selected 5568 locally admissible factorizations, and searched CRT lattices for actual signed cubic points. The parameter bound in covers.py was 110, using max(|m|,n)≤min(110 floor(√M),10¹³), with M the part of h prime to 3. The C++ sieve visited 710069634 lattice candidates and recovered 1231 points across the covers. The two certificates above are the independent jumps detected by finite-field Kummer characters against the marked point in this run. The factorization choice and finite bounds delimit this search; no rank upper bounds follow from it. [Counts](breadth1000/three-search.log)

The model also supplies twelve smaller independent rank-jump controls [here](jump-certificates.json). Some fail a local necessary condition on the original square fibre. An independent reversed squareclass search considered primitive ratios with max(A,B)/gcd(A,B)≤450 and cubic coordinate numerators and denominator bounded by 1800; no additional lift was found. [Reverse search](reverse.cpp) · [Counts](reverse.log)

Quick certificate regeneration uses Python 3, SymPy, PARI/GP for primality and 3-adic searches, and GMP for the optional C++ search. The GP path in seeds.py can be pointed at a local installation.

~~~sh
python locality.py
python analyze_covers.py
python breadth1000/analyze_covers.py
python direction3.py
python compact_sieve.py
JUMP_INDEX=1105 python compact_sieve.py
python positive_control.py
~~~
