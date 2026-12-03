# Global obstructions on the independently scaled cubic-gap family

Among the 1,324 everywhere-locally-soluble oriented choices, **208 have no rational solution with every coordinate nonzero**. Thus their open surfaces fail the Hasse principle. The projective closures have the boundary point (U,V,W,Z,L)=(0,0,1,1,0). Interchanging the two coefficient pairs gives symmetric choices, so the 208 entries form 104 orientation pairs. We do not claim pairwise nonisomorphism. A further 114 oriented choices exclude the entire cyclic subgroup of the known rational cubic point but have other Mordell–Weil classes still open. The Hasse and cyclic exclusion counts are both for the fully independent scale L in Z³−W³=TL³. [Family and exact local classification](README.md)

For example, take C=55⁶+80⁶, D=32⁶+43⁶ and T=81³−3³=531414. The open equations

    C U⁶ + D V⁶ + W⁶ = Z⁶,          Z³−W³ = 531414 L³

have a solution over every completion of ℚ with all coordinates nonzero. The seeded cubic elliptic curve has rank one, trivial torsion, and the reduction at 5 shows the known point P is not a rational double. At 2, the only allowable local character is 3, while P has character 7. Every rational point has local character 1 or 7, establishing the failure without searching heights. The local classification proves local solubility for this specific row as well as for the entire set.

## A local 2-descent character

Let E be Y²=X³−432T² with signed seed z=f,w=σe on z³−w³=T. Here z=Z/L, w=W/L. For p=2 or 3 for which 2/T is a local cube, the element r with r³=432T² exists uniquely in ℚₚ. The map δ:E(ℚₚ)→ℚₚ*/ℚₚ*² sends an ordinary point to X−r, the 2-torsion point (r,0) to 3r², and the identity to 1. It is a homomorphism. Intersecting a line with the cubic shows that the product of the three nonzero factors Xᵢ−r is a square. The limiting value at the exceptional point follows from Y²=(X−r)(X²+rX+r²).

Put ξ=X/r and η=Y/(36T)=(Z+W)/(Z−W). Then ξ³=1+3η² and r has square class 3. Consequently δ is the square class of ξ²+ξ+1, including ξ=1. At 3 its class is 3 for integral η and 1 for nonintegral η. Indeed integral η gives ξ≡1 mod 3 and ξ²+ξ+1=3 times a 3-adic unit congruent to 1 modulo 3. If η is nonintegral, ξ has a pole, and the expression divided by ξ² is 1 modulo 3.

At 2, an integral unit η is impossible, because 1+3η² has valuation 2, not divisible by three. Negative valuations of η are multiples of three. Reducing the preceding identity modulo 8 gives these square classes.

| v₂(η) | ≥2 | 1 | −3 | ≤−6 |
|---|---:|---:|---:|---:|
| δ | 3 | 7 | 5 | 1 |

For v₂(η)=1 one has ξ≡5 mod 8. For v₂(η)=−3 one has v₂(ξ)=−2 and (ξ²+ξ+1)/ξ²≡5 mod 8. The other two columns follow from ξ≡1 mod 8 or v₂(ξ)≤−4 respectively.

Normalize Z=1 and use the primitive pair numerator A from the [local test](README.md). At either place, solutions with both pair scales nonunits must be close to W³=1 or W³=−1. In the first branch 1−W is highly divisible, so δ=1; in the second 1+W is highly divisible, so δ=3. More precisely, at 2 the larger valuation among 1±W is at least 5, giving v₂(η)≥4 or ≤−4. At 3 the two signs have distinct reductions, giving integral or nonintegral η directly. The first branch requires A/(2T) to be a local cube. With at least one pair scale a unit, at 3 a unit W would satisfy W⁶≡1 mod 9, incompatible with the one to four unit base contributions in A. Thus W≡0 mod 3 and δ=3. At 2, a unit pair scale would force W even; then 1−W³ is odd, incompatible with v₂(T)≡1 mod 3 when 2/T is a cube. Hence δ lies in {1,3}; if no normalized A/(2T) is a cube, only the class 3 may occur.

For the example, C,D are both 1 modulo 8. Every primitive A has valuation 0 or 1. Since v₂(2T)=2, no A/(2T) can be a cube. At the seed η=(81+3)/(81−3) has valuation 1 and its character is 7.

## Cyclic and rational-point calculations

At good primes the code compares each allowed residue point with the two cosets 2E(𝔽ₚ) and P+2E(𝔽ₚ). The free-gap surface test retains the full binary sixth-power sum for C,D. It allows possible poles whenever the leading unit 2T times a cube can be a nonzero binary sum. The code skips primes where leading cancellation can introduce additional pairs. Combining the good reductions with the explicit wild characters excludes both parities on 322 oriented choices (161 absolute gaps). Thus no multiple nP on any of those choices gives a completion. All 322 seeds reduce to a nondouble at some good prime. PARI gives rational rank one and trivial torsion for 59 of the 161 gaps. Then P generates E(ℚ)/2E(ℚ); the very same character and finite-group obstructions apply to every rational point for the corresponding 118 choices. [Parity sieve](parity.py) · [Finite certificates](parity.json) · [Rank computations](parity-ranks.gp) · [Rank output](parity-ranks.jsonl)

For each of the other 102 absolute gaps, remove the cube factor by writing |T|=k³n, and compute a basis of everywhere locally soluble 2-covers of Y²=X³−432n². Every rational point maps into this 2-Selmer group. A quartic y²=R(x) maps by (A(x)/y²,B(x)/y³), satisfying the exact identity B²=A³−432n²R³. At a wild place, choose a rational x with R(x) a nonzero local square. This gives an actual local point on the cover. Its η valuation, independent of the sign of y, is

    vₚ(B(x)) − 3vₚ(R(x))/2 − vₚ(36n).

It determines δ on this basis class. At a good prime use a residue x with R(x) a nonzero square: its square root lifts locally, and evaluating the map gives a representative in E(𝔽ₚ)/2E(𝔽ₚ). Add the basis images for each global 2-Selmer label, or multiply the wild characters. All labels are eliminated on 90 additional oriented choices, 78 from two-dimensional Selmer groups and 12 from three-dimensional groups. Only the primes 2,3,7,19 appear in the final certificates. Because the full Selmer group is used as an upper bound, the argument does not require a Mordell–Weil basis. The remaining 1,116 locally soluble choices have no full exclusion by this calculation. [Quartic maps](parity-covers.gp) · [Coefficients](parity-covers.jsonl) · [Selmer sieve](cover-sieve.py) · [Surviving-label certificates](selmer-excluded.json)

The independent comparison lifts the root r directly in ℚ₂ or ℚ₃ and computes the square class of A(x)/R(x)−r. It agrees with the η method on all 344 wild-place basis tests. Sixty rational multiple tests separately exercise all four dyadic seed classes and both 3-adic classes. [Direct local-root check](direct-character.py) · [Output](direct-character.txt)

Run in this directory with Python 3, SymPy and PARI/GP 2.17.2. The absolute gaps for the 102 second-stage tests are listed explicitly. Each GP calculation seeds its internal choices with the absolute gap so runs can be reproduced independently. A PARI result reporting an incomplete rank interval is used only through its upper bound.

~~~sh
python3 parity.py
gp -fq -s 192M parity-ranks.gp
gp -fq -s 192M parity-covers.gp
python3 cover-sieve.py
python3 direct-character.py
python3 global-audit.py
~~~
