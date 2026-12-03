# Fixed imaginary quadratic field and fixed sum of the two bases

Write the normalized surface as 1+X⁶+Y⁶=NW⁶. Put T=X³+Y³, V=X³−Y³ and impose T²+2=dk², for d a positive square-free integer. A solution then gives V²+dk²=2NW⁶; in particular 2N must be a norm from K=Q(√−d). Given a representation A²+dB²=2N, all elements of that norm are (A+B√−d)(1+u√−d)/(1−u√−d) for rational u or u=∞. Thus k/W³ is the imaginary coefficient of this expression. The remaining sixth-power condition is essential: the two norm conics alone do not imply a solution.

## A positive infinite intermediate family

Fix X+Y=s>0 and write X−Y=t. Then T=(s³+3st²)/4, so (s³+3st²)²+32=16dk². For example, take d=19 and s=3. Both (X,Y)=(2/3,7/3) and (10/9,17/9) are positive pairs. The first has T=13, k=3. The induced elliptic curve is

    E: y²=x³+9234x²+22252401x.

It has P=(4275,584820). Under x=1539t², y=4·19·1539tk its third multiple gives another positive pair

    (77516/159879,402121/159879),
    T=45513072487/2840143849,  |k|=10481996097/2840143849.

The x-coordinate of 3P is 18017997430275/2840143849, in lowest terms. Translating x by 9234/3 yields an integral short Weierstrass model, so the Nagell–Lutz theorem proves P nontorsion. The homomorphism given by x modulo rational squares implies odd multiples of P always lift to rational t,k. The nonsingular real group is compact, so infinitely many odd multiples approach P, giving infinitely many positive pairs with varying T. Among the 437 actual datasets, the five zero-based indices 5,31,273,378,394 have 2N representable by this imaginary quadratic norm. The index-273 case at this particular value of s fails at 19; being a norm is only a necessary condition.

A second family uses d=2 and s=420/137. It contains (159/137,261/137). Both target norms below have explicit representations:

    index 207: 2N = 396613195222016² + 2·85444869142857²;
    index 266: 2N = 599870978472314² + 2·476810928857007².

For the model below, t is now cleared of the denominator of s. Its planted rational point P=(33034780800,40490026084569600) is nontorsion. This follows either from its nontrivial square class independent from 2-torsion and the certified rational torsion group, or from Nagell–Lutz on a short integral translate since the denominator of x(3P) is greater than one. Infinitely many odd multiples therefore give positive pairs satisfying this fixed quadratic field condition. The full genus-31 curves for these two targets have no rational point by the following second descent.

## The joint curve of genus 31

Let s=a/b in lowest terms, c=b(X−Y), and Z=bW. The full restricted problem can be written

    32 N Z⁶ = F(c) = c⁶+15a²c⁴+15a⁴c²+a⁶+32b⁶,
    R² = G(c) = d[a²(a²+3c²)²+32b⁶].

Here R=4dkb³. F and G are separately squarefree and have distinct zeros in the listed cases. The degree-twelve cover of the c-line is geometrically connected, since the sixth-root extension is totally ramified at a simple zero of F while the quadratic extension ramifies at separate simple zeros of G. Its four quadratic branch points contribute 4·6, its six sextic branch points contribute 6·10, and infinity is unramified. Riemann–Hurwitz gives genus 31.

At a good prime p>3844 the smooth projective curve has a point by Hasse–Weil. The normalisation remains smooth there: the simple branch sections stay disjoint after unramified base change, ramification is tame, and infinity is unramified since both degrees are multiples of the corresponding Kummer exponent. To find the bad primes, consider 2,3 and the divisors of d,a,b,N and the following factors (with m=b⁶):

    a⁶+32m,     a¹²−11a⁶m−m²,     2a⁶+m.

They suffice by the discriminants of F and G and their resultant. For G/d the two discriminants are −48922361856(a⁶+32m)(a¹²−11a⁶m−m²)² and 191102976a⁶m²(a⁶+32m), and their resultant is 1048576(a⁶+32m)²(2a⁶+m)⁴. At each remaining prime the JSON file exhibits either an exact rational argument in homogeneous coordinates where F/(32N) is a sixth power and G a square in Qₚ, or a simple root of F modulo p where G is a nonzero square. The latter choices lift to simultaneous local points. The real locus contains positive choices X,Y for every row since F,G are positive. All sign and denominator cases are allowed.

| d | s | Seed index | N | Number of finite places checked directly | Single prime proving the global obstruction |
|---:|---:|---:|---:|---:|---:|
| 1 | 7/6 | 8 | 13577950112717177240053898 | 537 | 19 |
| 2 | 330/7 | 207 | 85951838974948443947639674577 | 538 | 17 |
| 2 | 420/137 | 207 | 85951838974948443947639674577 | 538 | 11 |
| 2 | 420/137 | 266 | 407271257284147493894085255347 | 539 | 11 |

## Rational-point obstruction

Set A=9da², B=6da⁴ and C=Ad(a⁶+32b⁶). The quartic R²=G(c) maps to E:y²=x³+Bx²+Cx by (x,y)=(Ac²,AcR). For the standard 2-isogeny descent, δ:E(Q)→Q×/Q×² sends a finite point of nonzero x to the class of x, the identity to 1, and the rational 2-torsion point (0,0) to C. Since 2E(Q) lies in its kernel, there is an induced map on E(Q)/2E(Q). The rational torsion group on all three curves has order 2. The exact Mordell–Weil ranks and the independent squareclasses shown below imply that the induced map is injective.

| d,s | Rank | Independent x-squareclasses, with torsion last |
|:---|---:|:---|
| 1, 7/6 | 1 | 3·59, 59·27299 |
| 2, 330/7 | 2 | 2, 11, 2·124297·324693067 |
| 2, 420/137 | 1 | 2, 2·616415564881 |

The GP certificate proves all ranks and torsion groups, checks each displayed point and fully certifies the two descent fields Q and Q(√−2). The latter field is uniformly small because B²−4C=−1152d²a²b⁶. For d=1 the candidate points therefore lie in 2E(Q). For d=2 they lie in P+2E(Q), with P any of the planted points of class 2.

At the prime in the final column above, compute this necessary coset inside E(Fₚ), and separately all E(Fₚ) points satisfying the sextic reduction after substituting c²=x/A. For the identity use the pole condition that 1/(32N) is a local sixth power modulo p. The intersection is empty in each case. The triples (elliptic group size, coset size, sextic-compatible count) are (24,6,4), (16,4,6), (8,2,4) and (8,2,4). This covers points with c nonintegral at the chosen prime. Rational points at infinity are impossible because 32N has at least one prime of odd valuation away from 2, while c=0 would require d(a⁶+32b⁶) square, ruled out by the displayed classes. Thus these are concrete failures of the Hasse principle on four fixed-field, fixed-sum curves on the source. Other values of X+Y or d remain possible.

## Reproduction

Run GP on rank-certificate.gp, and run python3 verify.py with SymPy installed and GP available. The local code uses the 437 seed factorizations in ../ternary-brauer-r8/factors.jsonl. The four everywhere-*.json witnesses named in the table and verification.txt provide finite-place certificates. The auxiliary files triples.cpp, target.py and places.py record how the candidates were discovered.

## Two more Hasse principle failures via alternate elliptic quotients

The primitive triple (354,570,721) gives d=2, X+Y=132/103 and k=408444337/721³. For both seed indices 71 and 193 the complete genus-31 curve has points over every completion. Each certificate checks 538 finite places directly and handles all larger good primes by the genus bound. Both curves have no rational points.

To see this, set H=32N, q=a⁶+32b⁶ and let F be the sextic above. The curve equation is F(c)=HZ⁶. The pair (Hc²,H²Z³) lies on the elliptic curve

    y²=x³+15a²H x²+15a⁴H² x+qH³.

For c≠0 the pair (qH/c²,qH²Z³/c³) lies on

    y²=x³+15a⁴H x²+15a²qH² x+q²H³.

Both identities follow by substitution. For the first quotient at seed 71 and the second at seed 193, alt-cert.gp independently returns a rank upper bound of zero and trivial rational torsion. Thus no affine image exists. At seed 193 the omitted point c=0 would require q/H to be a sixth power, although 59 divides H to valuation one and q≡21 mod 59. Points over infinity would require 1/H to be a sixth power, precluded at 19 for seed 71 and 59 for seed 193. This brings the number of certified fixed-field, fixed-sum Hasse principle failures to six.

The PARI 2.17 reference entry for ellrank states that the 2-Selmer rank C, rational 2-torsion rank T and Cassels-pairing rank s are computed unconditionally, and gives the unconditional upper bound C−T−s. Thus the upper bounds returned here need no independent certificate of the entire (including odd-part) class group of the cubic descent field. The class-group certification performed separately on Q and Q(√−2) for the first four examples is specific to their auxiliary quartic elliptic curves. [PARI ellrank reference, Technical explanation](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellrank)
