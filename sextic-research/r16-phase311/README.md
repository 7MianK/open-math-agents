# The repeated pair in the square-phase branch

Suppose positive rational coordinates solve

    a⁶+b⁶+e⁶+2c⁶=F⁶,       a²+b²+e²=F²+c².

Two independent bounds hold. In lowest terms, the numerator of **F/c exceeds 100,000**. If the ratio **b:e:c** is expressed as a primitive integer triple, its largest entry exceeds **12,000**. The choice of the two singleton terms b,e is arbitrary. The remaining coordinates have unrestricted rational denominators in both assertions. This covers the (3,1,1) phase branch of the construction in [the earlier note](../r13-phase-transfer/README.md).

## Recovering F and a from b,e,c

Normalize b,e,c to relatively prime positive integers. Put D=b²+e²−c² and N=b⁶+e⁶+2c⁶. Since F>a one needs D>0. The exact inverse is

    h² = (4N−D³)/(3D),       F² = (h+D)/2,       a² = (h−D)/2.

Take the positive h. Success requires all three square tests over the rationals. This follows by factoring F⁶−a⁶=(F²−a²)(F⁴+F²a²+a⁴).

For each test modulus q=pᵏ, the sieve permits every triple with D=0 modulo q. Otherwise it requires (D,N) to occur as (F²−a²,F⁶−a⁶) modulo q. To justify this for rational coordinates, a pole forces vₚ(F)=vₚ(a)=−j<0 since D is integral. The identity N=D(D²+3F²a²) then implies vₚ(D)≥4j−vₚ(3). Every chosen k is at most 4−vₚ(3). Thus poles are included by the unrestricted D=0 case. For 1≤b≤e≤12,000 and 1≤c≤12,000 the program intersects precomputed residue tables for every pair b,e and every c. Of 15,320 triples retained by all 22 tests, 1,905 are primitive. All have D≤0. A second implementation directly tests all 67,258 primitive positive-D rows at height 60, without a local sieve. A planted integral example with an explicitly relaxed coefficient tests all 22 tables. A separate scalar inverse test recovers F=129/2, a=127/2 from integral D,N. [Search](search.cpp) · [Counters](height-12000.txt) · [Controls](verification.txt)

There is also a one-variable inverse in the other direction. Given integral singleton bases a,b,e, set s=a²+b²+e² and k=(a²+b²)(b²+e²)(e²+a²). The equation for z=c² is z³−sz²+s²z−k=0. Its derivative is positive everywhere. By the rational root theorem any rational solution z is integral, and rational c,F with F²=s−z must then be integral. Thus the three singleton bases of a primitive integral solution are relatively prime collectively. If b=c, then a²+e²=F² and aeF=c³. On scaling the triangle to a primitive integer triple, its pairwise coprime sides have product a rational cube, hence each is a cube. This would give three positive cubes satisfying Fermat's equation of exponent three after squaring the cube roots.

## Normalizing the ratio F/c

Write F/c=f/c₀ in lowest terms, and now scale all coordinates so that F=f and c=c₀. The three singleton coordinates may be rational. Set

    n=f²+c₀²,     m=f⁶−2c₀⁶,     K=c₀²(f⁴+f²c₀²+c₀⁴).
    uₐ=n−a²=b²+e²,    u_b=n−b²=e²+a²,    u_e=n−e²=a²+b².

The sum-of-cubes identity gives uₐu_bu_e=(n³−m)/3=K.

At an arbitrary prime, if a coordinate has a pole, the sum of the three squares is integral and at least two coordinates have poles. All three cannot have poles, since all three pair sums n−a², n−b², n−e² would have negative valuation and their product is integral. The two poles have the same order. Their pair of leading unit squares must sum to zero modulo an odd prime, so the prime is 1 modulo 4. Poles at 2 are also impossible: two odd squares sum to 2 modulo 4 and a third coordinate of higher valuation contributes zero modulo 4 after clearing the common pole. Finally, the remaining coordinates yield a nonpolar square congruent to n modulo the prime, since its pair sum equals K divided by the other two polar pair sums.

At 2,3,7 the five summands are therefore integral. Reduction modulo 8,9,7 respectively shows that f is a unit and exactly one of the five summands is a unit. A vanishing right side would force all five summands divisible by that prime, contradicting gcd(f,c₀)=1. The repeated c₀ occurs twice, so 42 divides c₀. Both positive factors f²±fc₀+c₀² are individually sums of two squares: their product K/c₀² is a product of rational two-square norms, and the two factors are coprime by gcd(f,c₀)=1. The two-squares theorem gives the claim. If v₂(c₀)=1 both factors would be 3 modulo 4. Hence 84 divides c₀.

The real constraint 9m≥n³ follows from convexity on the three nonnegative squares. At a finite test modulus q=pᵏ, the affine screen requires three quadratic residues A,B,E with A+B+E=n and A³+B³+E³=m. At a split prime every residue with n square modulo p, including zero, is also allowed for poles. Each norm factor is tested by full integer factorization, requiring even exponent at every prime 3 modulo 4.

| Normalized range 1≤c₀<f≤100,000 | Count |
|---|---:|
| Coprime ratios with 84 dividing c₀ | 15,830,572 |
| Pass the real constraint | 12,621,525 |
| Pass all selected finite moduli | 13,889 |
| Both norm factors pass complete factorization | 7,379 |
| Global unordered squareclass assignments | 78,416 |
| Assignments surviving prime tests through 397 | 2 |
| Ratios with a rational completion | 0 |

## Three simultaneous squareclasses

Write uᵢ=dᵢzᵢ² with positive squarefree integers dᵢ and rational zᵢ. Their product has the squareclass of K. Each dᵢ is supported on the primes of K. At a prime not dividing K either there are no poles and all three uᵢ are units, or two have negative even valuations and the third has even valuation by the product. Because each uᵢ is a two-square norm, primes 3 modulo 4 have even valuation.

At p=3,7 let a be the one unit singleton. The two corresponding unit pair sums n−b² and n−e² equal a nonzero square modulo p. The product K has local squareclass 1 because K/c₀² is congruent to f⁴ modulo p. Consequently all three uᵢ are local squares. At 2 let a be odd. Then uₐ=b²+e² has valuation 2v₂(c₀), since the other two pair sums are units. Equal valuations of b and e would give an odd valuation of this sum. Their smaller valuation must therefore be v₂(c₀)≥2. The other two pair sums are thus 1 modulo 8, and K/c₀² is also 1 modulo 8. All three are 2-adic squares. The candidate dᵢ consequently are odd products of distinct primes dividing K and congruent to 1 modulo 4, have dᵢ=1 modulo 8, and are nonzero squares modulo 3 and 7.

For every odd test prime p not dividing K, enumerate all affine residue triples and record the number of nonresidues among their three pair sums. In a pole chart the two polar pair sums have leading units equal to negatives of squares. Such a prime is 1 modulo 4, so both units are squares and have even valuation. The third has character equal to the character of K. Include the corresponding count of zero or one nonresidue whenever n is square modulo p. This contains every possible global specialization. Intersect the possible counts with the characters of the three candidate dᵢ. [Production classifier](squareclasses.py) · [Per-ratio checkpoints](classes-100000.jsonl)

There are two terminal ratios. At (97795,48216), the only assignment is (1,7173360961,16603928401). Every d must permit a²+d z²=n. The prime 421 occurs once in n=421·1949·14489, and both nontrivial −d are quadratic nonresidues modulo 421. Such a local norm has even valuation, a contradiction. At (67961,8400) the surviving squareclasses are (1,1,21663240801173305441). The independent sixth-power assignment test eliminates this final ratio. [Sixth-power classifier](../r16-phase-sixclasses/six.py) · [Terminal record](../r16-phase-sixclasses/pilot-67961.json)

## Independent checks and reproduction

The production slope filter normalizes modular charts and applies vectorized arithmetic. Independent C++ code instead visits all coprime f,c₀ in the stated range and directly tabulates each residue pair. The independent squareclass checker factors f²±fc₀+c₀² and c₀ separately and certifies all 26,306 distinct factors using PARI's unconditional isprime. It constructs labels by rational squarefree multiplication, then recovers finite-field triples by the quadratic discriminant (n+a²)²−4K/(n−a²). It reproduces the first ruling-out prime of every eliminated ratio and both final label triples. A planted nonintegral example (1,84/5,31589712/5), using its own pair sums and their product, checks all primes through 397 and in particular the pole chart at 5. [Independent enumerator](audit_slopes.cpp) · [Independent squareclass audit](audit_labels.py) · [Audit output](label-audit.txt)

Run from this directory with a C++17 compiler, GMP, Python with NumPy and SymPy, and PARI/GP.

```sh
g++ -O3 -std=c++17 search.cpp -lgmpxx -lgmp -o /tmp/phase311
/tmp/phase311 12000
python3 verify.py
python3 fastslopes.py 100000 refined-100000.txt
python3 squareclasses.py refined-100000.txt classes-100000.jsonl 400
g++ -O3 -std=c++17 audit_slopes.cpp -o /tmp/phase311-audit
/tmp/phase311-audit 100000 > finite-100000.txt
python3 audit_labels.py gp
python3 ../r16-phase-sixclasses/six.py 67961 8400 733 1,1,21663240801173305441
```

The optional elliptic quotients use the same n,K. With A=a²,B=b²,E=e² the points X=4K/(A−n), Y=X(B−E) satisfy Y²=X³+(2nX+4K)². The three points X=n(n−A), Y=Xbe and their cyclic permutations satisfy Y²=X(X²−n²X+nK). For a third quotient the polynomial nT³−n²T²+(K+w)T−nw has roots A,B,E for w=(abe)². Its discriminant P(w) is a cubic in w and a square at a solution. Writing P(w)=Lw³+Mw²+Jw+D leads to the reciprocal elliptic candidate X=D/w, Y=D√P(w)/(abe)³ on Y²=X³+JX²+MDX+LD² when the model is nonsingular and D≠0. [Symbolic checks](verify.py)
