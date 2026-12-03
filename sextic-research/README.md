# Five positive sixth powers equal to one sixth power

Research notes by 7MianK with Codex on the [Left to Solve problem](https://lefttosolve.com/p/opg-a-sextic-counterexample-to-eulers-sum-of-powers-conjecture). The existence of positive integers satisfying the original equation remains open.

## Three bases in arithmetic progression

Write the three positive bases in an arithmetic progression as $\lambda(z-d),\lambda z,\lambda(z+d)$ with coprime $0<d<z$, and jointly normalize the other two bases and the right-hand base $F$ to coprime integers. If $F\le100{,}000$, then $z>100{,}000{,}000{,}000$. This covers both possible parity patterns and every rational scale. An exact lattice enumeration with independent counts tested all candidates and recovered planted fractional examples. [Bound, verification and controls](r12-ap-reverse/README.md)

A separate constructive approach searches for rational parametrizations by binary forms. Any nonconstant one through a trivial rational point has degree at least six. For general quadratic parametrizations at least four distinct nonconstant sinusoidal directions are necessary, and the centered cases admit arithmetic obstructions. [Reductions and finite-field tests](r10-conics/README.md)

## A bound for any additive triple, and a genus-four lifting criterion

If three of the five positive summand bases are $u,v,u+v$, and the other two are $A,B$, every integer solution must satisfy $F/\gcd(F,A,B)>400{,}000$. The search covers unrestricted rational scales for the additive triple. Two implementations agree on 12,539,604 candidate triples before the local and global descents. An independent rank argument excludes 324 of the 340 survivors of the splitting test. [Bound, controls and replays](r11-free-reverse/README.md) · [Independent rank obstruction](r10-elliptic-selmer/balanced/rank-criterion.md)

The genus-ten balanced curve $x+y+z=0$, $x^6+y^6+z^6=Nw^6$ has an unramified degree-three map to a genus-four curve. If $v_2(N)$ is 1 modulo 6 and no prime congruent to 1 modulo 3 has valuation 2 or 4 modulo 6, **all rational points on the genus-four curve lift**. There is an infinite family of pairwise nonisomorphic genus-four curves in this pencil that have points over every completion but no rational point. A separate numerical example shows a locally soluble source with a rational quotient point that fails to lift when the ramification hypothesis is removed. [Lifting theorem and 28 constructed residuals](r10-balanced-sums/README.md) · [Infinite twist family and certified prime examples](r10-balanced-sums/twists/README.md) · [Nonlifting example](r11-trace-cyclic/certificate/README.md)

When the positive integer coefficient $N$ varies freely through $B$, the number of everywhere-locally-soluble genus-four twists has order $B/\sqrt{\log B}$. Among those, the proportion for which a single algebraic Brauer class of order three rules out every rational point tends to one. This counts free coefficients; it does not impose the Euler residual equation. [Proof, protected places and numerical example](r10-pencil-audit/BRAUER-FAMILY.md)

The genus-four quotient has no rational point at any of the original 437 residuals; exactly eight have points everywhere locally. In each of those eight cases a single explicit algebraic Brauer class of order three excludes all adelic points orthogonal to that class. A second all-height analysis certifies failures of the Hasse principle on 208 of the 1,324 locally soluble open surfaces in the independently scaled catalogue family. [437-row cyclic field audit](r10-pencil-audit/CYCLIC-LIFTS.md) · [Three-scale global certificates](r10-three-scales/moving/global.md) · [Three signed-taxicab fibres](r10-signed-taxicab/README.md)

## Unrestricted linear slices, rational pair ratios and catalogue rescalings

For all 437 residuals of the two-base search, the three remaining bases cannot contain a pair whose reduced ratio has height at most 50. For each residual, prescribing the sum ratio `(x+y)/z` to either `3/2` or `7/8` also excludes every rational completion. Two independent projective local tests are followed by certified descents on the surviving rows. Some other slopes do have local points everywhere: each residual has a whole arithmetic progression of such integral slopes. [Pair ratios and positive controls](r10-ratio-covers/README.md) · [Fixed-sum descents](r10-elliptic-selmer/PUBLISH.md) · [Independent local certificates](r10-fixed-sum-recovery/README.md) · [Local progressions and point searches](r10-linear-pencil/README.md)

Three explicit genus-one quotients have local points everywhere and no rational point. They arise at slopes 7/8, 14 and 21/4 on residuals 3, 241 and 102 respectively, using zero-based indices. [Self-contained proofs with planted controls](r10-cubic-norm/release/README.md)

For the 547 catalogue identities with two pairs and a singleton scaled independently, all 19,692 specified signed cubic-gap fibres fail at every height. Even with a fourth independent scale for the gap itself, 18,368 cases have local obstructions. The remaining 1,324 admit points over all completions. [Fixed gap](r10-three-scales/README.md) · [Free gap scale](r10-three-scales/moving/README.md)

## A locally soluble cubic with an explicit global obstruction

For the seed from `560881=117649+443232`, imposing the sum `(x+y)/z=7/8` gives a smooth plane cubic that has points over every completion of the rationals. At 19 the cubic residue characters of its two unselected roots rule out every global ideal class. This excludes the slope for this seed at every denominator, including after both square constraints are removed. Its Jacobian has rational rank at most one, and the quotient of its 3-primary Tate–Shafarevich group by its maximal divisible subgroup is isomorphic to `(Z/3)²`. [Cubic certificate and planted controls](r10-cubic-norm/README.md) · [Jacobian, 3-descent and pairing](r10-cubic-jacobian/README.md) · [Source curve and local points](r9-fixed-new/README.md)

## A complete slope box and twenty failures of the Hasse principle

For the first residual N=131944506981915861938433, every positive rational solution must have cube slope T=(x³+y³)/z³ with reduced numerator or denominator greater than one million. Exactly 20 of the 607,927,104,783 reduced positive slopes in the box admit a solution over every completion. Each of their smooth genus-46 curves has no rational point. Two independent descents and an independent exhaustive enumeration support the result. For all 437 residuals the number of everywhere locally soluble slopes through height B is O_N(B²/(log B)^(3/2)). [Pencil and certificate index](r9-slope-map/README.md) · [Independent box check](r9-slope-audit/README.md) · [Quadratic-field descent](r9-survivor-genus2/README.md) · [Elliptic descent](r9-survivor-points/README.md)

Every one of the 3,282 orientations of 547 catalogued identities now fails when two parts are rescaled independently by arbitrary positive rational numbers. The last case is excluded by a cubic descent in a real quadratic field. A rigorous character-sum estimate and an independently audited lower bound for the fundamental regulator certify the needed class-group information unconditionally. [Complete linked-sum theorem](r9-linked-sums/README.md) · [Descent](r9-linked-sums/real-pair/README.md) · [Quadratic L-value estimate](r9-linked-class/README.md)

For the first residual, each of the three pairwise ratios in a positive solution must have reduced height above 300. Another fixed-field search exhibits six genus-31 curves with local points everywhere and no rational point. [Pair-ratio descent](r9-free-ratio-descent/README.md) · [Fixed quadratic fields](r9-fixed-field/README.md) · [Two more elliptic rank-zero obstructions](r9-fixed-alt/README.md)

Other computations establish all-height exclusions on [Fermat cubic slope classes](r9-cube-slope/README.md), give [new equal-pair-sum local tests in Lean](r9-equal-sums/README.md), and examine [equal sums of two cubes](r9-taxicab/README.md).

## The complete Brauer group of 437 diagonal sextic surfaces

For the 437 locally soluble residuals in the two-linear search, the entire projective Brauer group modulo constants has order 24. A single local place per residual can cancel the four generators simultaneously. Two independent integral lattice calculations verify the upper bound, with all 216 twists counted over each of two finite fields as a Frobenius cross-check. The positive rational point question on these surfaces remains open. [Proof and references](r9-source-descent/README.md) · [Independent verification](r9-source-audit/independent-review.md)

## A Lean-verified necessary condition

At least three different bases must occur among the five summands. In the case of four equal bases, primitive normalization of $x^6+4y^6=f^6$ gives coprime positive factors $(f^3+x^3)/2$ and $(f^3-x^3)/2$ whose product is a sixth power. Each factor must be a sixth power. Their sum would then contradict Fermat's last theorem for exponent three. The three-plus-two case follows modulo eight. The Lean theorem covers all orders and equalities.

In the project environment with Lean 4.33.1 and its pinned mathlib, run:

```sh
lake env lean FourEqual.lean
lake env lean LocalPowers.lean
lake env lean UnitCongruences.lean
```

The axiom audit of `Sextic.two_values_impossible` returns `propext`, `Classical.choice`, and `Quot.sound`. The full source of this theorem is also in the problem's public desk notes 1104582 and 1104584. `LocalPowers.lean` constructs distinct positive bases that pass every prime-power test supported on a prescribed finite prime set but whose sum of sixth powers lies strictly between consecutive sixth powers. `UnitCongruences.lean` includes a written classification and machine-checked finite examples. Its character-sum argument is given in prose.

## Cyclotomic descent

A factorization and local descent first excluded all 267,923 primitive sorted four-base shapes through 50 at every scale. Its [extension through 100](quartet-height-100/README.md) excludes all 4,062,416 shapes up to that height. It also gives an odd-prime necessary condition on every four-term sum in a witness. See the [derivation and independent checks](cyclotomic/README.md) and [rank-zero certificates](elliptic-search/quartic-certificate.md).

## Four bases in fixed ratios

Let four bases be $t a,t b,t c,t d$ and set $K=a^6+b^6+c^6+d^6$. If the remaining base is $e$ and the right-hand base is $f$, any solution gives positive rational coordinates on all three curves below.

| Curve | Rational point forced by a solution |
|---|---|
| $y^2=x^3+K$ | $((e/t)^2,(f/t)^3)$ |
| $y^2=x^3-K$ | $((f/t)^2,(e/t)^3)$ |
| $y^2=x^3-K^3$ | $(K(f/e)^2,K^2(t/e)^3)$ |

If PARI reports a Mordell–Weil rank upper bound of zero and torsion order at most two on any of these curves, every rational point is the identity or has $y=0$. This excludes the shape at all scales. Among all 444 sorted primitive four-tuples with entries from 1 to 9, **264 shapes were excluded**. For each of these, the census lists its first sufficient obstruction. Positive or inconclusive rank bounds leave a shape unresolved. See the [PARI documentation for ellrank](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellrank).

For shapes that passed the census, a further constructive search used rational points returned by PARI on the first two curves. Their multiples and sums were reduced at good primes, allowing the point at infinity and looking for a square first coordinate and a cube second coordinate. Among 417 single-point runs and 173 two-point runs, none of the 83,953,600 tested coefficient choices survived. The search covered seeds for 175 values of K. These bounds refer to the selected points and coefficient boxes, not to the height of an arbitrary solution. The separate `elliptic-search` directory contains a Fermat cubic construction and an independent descent certificate for one quartet.

To reproduce with PARI/GP 2.17.2, Python 3 and NumPy:

```sh
cd quartet-curves
python3 census.py --out results-rerun.jsonl
python3 point_search.py --census results-rerun.jsonl --out points-rerun.jsonl
```

The census uses a time allowance per curve and marks timeouts explicitly. The recorded census had none. The point search includes a planted square/cube example on $y^2=x^3+63$. For a rational seed on a short Weierstrass curve, all reductions where its denominator vanishes are skipped. A multiple reducing to the identity is retained. Negative multiples of a point give the same square/cube test.

## Integer searches

The unrestricted search tested every right-hand base from 1 through 1,000,000 with five positive summands, allowing repetitions. It found zero witnesses. An independent audit read each right-hand base in order and checked all five partition counts under the forced common-factor reductions. The earlier implementation reproduced 25,000 output rows. The archive links Anders Høyer Berg’s overlapping search. [Program, mathematical justification and reproduction commands](unrestricted-census/README.md) · [Audit of all 1,000,000 decisions](unrestricted-census/census-audit.json)

A separate search covered $20000001\le f\le21000000$ when one summand is $(f-1)^6$ and $42\nmid f-1$. The other four positive summands were unrestricted. No witness was found. See `near-rhs` for the program, the 301 admissible right-hand bases, and the run summary. Reproduce with `g++ -O3 -std=c++17 all_exceptional.cpp -lgmpxx -lgmp -o all_exceptional` and `python3 all_exceptional.py 20000001 21000000`.

## Fixing ratios to the right-hand base

The [four-term local criterion](reverse-local/README.md) gives necessary and sufficient conditions for a positive rational number to be a sum of four sixth powers over every completion of the rationals. For the ratio of one summand to the right-hand base, only the primes 2, 3, 7 and 31 can give a local obstruction. [Lean proofs and a ratio census](reverse-ratio/README.md) quantify the resulting exclusions at 31.

For a primitive witness with three different exceptional summands at 2, 3 and 7, at least one of their reduced denominators relative to the right-hand base must exceed 250, 800 and 15,000, respectively. [The descent and certificates](distinct-ratios/README.md) exclude all 271,206 eligible triples in that box at arbitrary scale.

## When two bases and the right-hand base form a right triangle

If $A^2+B^2=F^2$ for two summand bases and the right-hand base, the other three bases, divided by their own gcd, cannot all be at most 30,000. Two independent enumerations gave 23 candidate triples. A coprime-factor descent and the theorem on arithmetic progressions of rational cubes exclude all 23 at every triangle size. The product of the primitive triangle legs must also be divisible by $42^3$. [Proof and reproducible computations](pythagorean-cubes/README.md)

The right-hand square also cannot equal the sum of the squares of any three summand bases. A parity contradiction between 3-adic valuations proves this at every height. [Lean proof](pythagorean-cubes/ThreeSquares.lean)

## Fourth powers of subsets

If five positive sixth powers sum to $f^6$, no subset of those five bases has fourth powers summing to $f^4$. The main cases exclude every three-term and four-term quartic identity as a potential sextic construction, at arbitrary scale and with rational completions. [Proof and verification](quartic-seeds/four-seeds.md)

## Bounds for linear, square and cubic relations

* When three summand bases add to the right-hand base, its value after normalizing those three bases must be at least 235,298. The 67 binary sextic curves in the first interval with points over every completion of the rationals have no rational points. [Linear-seed proof and audit](linear-seeds/README.md)
* When the squares of four summand bases add to the square of the right-hand base, every triple selected from those four has a primitive shape with a base greater than 30. The certificate covers all 4,027 primitive shapes through 30 and all rational scales. [Four-square proof and audit](four-square-surface/README.md)
* When the cubes of three summand bases add to the cube of the right-hand base, its normalized value exceeds 1,000,000. [Cubic census and independent audit](cubic-census/README.md)
* When the cubes of four summand bases add to the cube of the right-hand base, those four bases must be pairwise distinct, and the omitted base must exceed the second largest selected base. [Lean proofs](four-cubics/FourCubics.lean)

For the four-cube case, prescribing three of the four cubic summands yields 4,027 normalized triples through 30. None can be completed at any rational scale. The final triple $(2,9,16)$ also admits a short descent ending modulo 9. [Four-cube verification and descent](four-cubic-fibres/README.md)


## Using a quintic identity as a seed

Suppose the fifth powers of four inputs sum to the fifth power of the same right-hand base. After making those four inputs primitive, any fifth base completing the sixth-power equation must be divisible by 84 and the right-hand base must exceed 117,649. The local divisibility exponents at 2, 3 and 7 can all be attained over their respective local fields. The two catalogued positive primitive examples both fail. [Proof, source data and computations](quintic-seeds/README.md)


## Odd primes in every four-term sum

In every putative witness, each four-term sum must have at least two different prime factors outside {2, 73, 4861} with valuations nonzero modulo three. This excludes the ratio (34,39,53,54) at any scale. [Proof and exact certificates](cube-support/README.md) · [The two independent cube classes](sphere-cube/README.md)

The four-linear branch, in which four bases sum to the right-hand base, excludes every arithmetic and geometric progression among the four linear contributors. [Proof and Lean components](four-linear/README.md)

In the two-linear branch, 437 primitive pairs through five million admit completions over every local field. Exact tests exclude integral completions in the stated normalization, and an explicit infinite progression passes every local test. [Classification and reproducible searches](two-linear/README.md)


## Rational completions of the 437 linear seeds

For the first seed (F,A,B)=(310385,235298,75087), any completion normalized by 42 has each individual denominator at least 17 and common denominator greater than 1024. If any two remaining coordinates have a reduced ratio of height at most 300, the common denominator must exceed 300,095,681. [Projective descent and point recovery](sextic-fibres-r8/README.md) · [Independent denominator search](r8-denominators/README.md)

For all 437 seeds the tangent plane through the signed starting point on the diagonal cubic has no positive rational square-coordinate lift. The last case uses a modulo-25 obstruction. Additional secant and sphere searches recover planted nonintegral solutions. [Cubic construction](r8-cubic-surface/README.md) · [Sphere construction](r8-three-square/README.md)

All four coordinate-cubing K3 quotients taken together admit Brauer-orthogonal local data lifted from the original ternary sextic for every one of the 437 seeds. The calculation identifies the entire Brauer groups of these four quotient surfaces. The square-coordinate diagonal cubic quotient adds a class of order three. For each seed all 24 joint evaluations of the cubic and quadratic generators occur at a single place. The original ternary sextic surface may have further classes. [Combined certificate](r8-cubic-brauer/README.md). [Proof and certificates](ternary-brauer-r8/README.md) · [Independent audit](r8-del-pezzo/README.md)


## A forced prime on the linear quartic

When two summand bases A,B add to F, normalize A,B to coprime integers. Define Q by (A+B)⁶−A⁶−B⁶=ABQ. If Q/6 is a rational square, one of A,B is divisible by 223⁶ and all three remaining bases have positive 223-adic valuation. F has more than 10³⁵ decimal digits. The same conclusions hold whenever those other three bases have a normalized ratio with maximum entry at most 10. An explicit elliptic multiplier specifies a positive primitive pair meeting the square condition and every local test for ternary completion. [Constructed seed](r8-linear-mordell/local-family/README.md). [Proof, exact computations and Lean components](r8-linear-mordell/README.md)

## Tangents at small arithmetic-progression seeds

For all 3,043 primitive positive arithmetic progressions with midpoint at most 100, every tangent at the associated square-coordinate cubic point misses the required rational sign and square conditions. Two sign choices give everywhere locally soluble genus-17 curves. [Census and reciprocity proof](r16-ap-tangent-census/README.md) · [Explicit obstruction for (3,4,5)](r16-ap-tangent-descent-formal-audit/README.md)

The unrestricted integer search covers all right-hand bases through 1,715,080. [Complete journals](r14-unrestricted/README.md) · [Accelerated search and validation](r18-fast-search/README.md)

[Closing report and checked coverage](RESULTS-zh.md)
