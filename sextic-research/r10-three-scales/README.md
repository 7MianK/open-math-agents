# Three independent scales and signed cubic-gap fibres

Take one of the 547 checked identities f⁶+a⁶+b⁶=e⁶+c⁶+d⁶ and put C=c⁶+d⁶, D=a⁶+b⁶. A solution of

    C U⁶ + D V⁶ + W⁶ = Z⁶

with nonzero rational coordinates gives a five-to-one identity after taking absolute values and clearing denominators. The two pairs and the remaining singleton have independent scales. The all-height result here concerns the fibres on these surfaces with

    (Z/U)³ − (W/U)³ = f³ − σe³,   σ ∈ {−1,+1}.

**None of the 19,692 fibres has a rational solution with U,V,W,Z all nonzero.** The cubic gap on a general three-scale solution can take other values. Each of the 547 catalogue identities gives two orientations, three choices of singleton on each side, and two signs. The routine checks that all 19,692 coefficient triples (C,D,T) are distinct, where T=f³−σe³. [Input catalogue and identity verifier](../r9-linked-sums/README.md) · [Fibre generator](fibres.py)

Write z=Z/U, w=W/U, s=V/U. The distinguished pair (z,w)=(f,σe) solves z³−w³=T and gives s⁶=−1. A different point yields a five-term witness precisely when

    z³−w³=T,    (z⁶−w⁶−C)/D=s⁶

with z,w,s all nonzero rationals. The three equations obtained by eliminating one cube are w³+T=z³, D s⁶=2T w³+T²−C, and D s⁶=2T z³−T²−C. The smooth projective cubic z³−w³=T is the Mordell curve Y²=X³−432T². Away from the coordinate poles the maps are X=12T/(z−w), Y=36T(z+w)/(z−w), z=(Y+36T)/(6X), and w=(Y−36T)/(6X). The residual sixth-power test can therefore be applied to its rational points without selecting denominator bounds.

When the cubic gap instead has a freely varying independent scale L, the same catalogue yields 18,368 local obstructions and precisely 1,324 everywhere-locally-soluble surfaces. [Independent cubic-gap scaling](moving/README.md)

## Finite-place exclusions

* **17,764 fibres** fail at a prime p not dividing 6DT. For integral w both w³ and w³+T must be cubes, and (2T w³+T²−C)/D must be a sixth power. The test enumerates the full residue sets. For a pole of w of order k, z has the same order and the leading term of the last expression is (2T/D)w³. Its unit can be a sixth power only if 2T/D is a cube in the residue field. The reported obstruction primes exclude this case as well.
* **1,893 fibres** have an odd prime p≡3 mod 4 dividing T to an exponent n not divisible by three, with p∤D. The seed identity gives C≡D mod p. When vₚ(2Tw³)>0 the required sixth power is −1 mod p, a nonsquare. When vₚ(2Tw³)<0 its valuation equals n+3vₚ(w), which is not divisible by three. Equality cannot occur because 3∤n.
* **32 fibres** fail the higher-power valuation test, 24 at 2, seven at 3 and one at 7. For integral w enumerate w³ modulo pᵏ and check both numerator classes against all local cubes and D times local sixth powers. If w has a pole j>0, put h=(pʲw)³. Then h+p³ʲT must be a cube and 2Th+p³ʲ(T²−C) must be p³ʲD times a sixth power. The table of allowed numerator residues includes values coming from fractional sixth roots whenever the coefficient is divisible by p. For sufficiently large j the second numerator is 2Th times a unit in 1+p^(2vₚ(6)+1)ℤₚ, which is a sixth power by Hensel. Thus an obstruction to 2T/D being a local cube rules out every j with 3j+vₚ(T²−C)>vₚ(2T)+2vₚ(6). All smaller j are tested explicitly.

An independent checker enumerates s⁶ first at good primes and solves for the two required cubes. At the exceptional primes it computes numerator residue sets directly, retaining the unknown higher digits whenever a numerator reduces to zero. Five planted rational solutions with nonintegral scales survive the tests. One uses 1729=1³+12³=9³+10³ and s=1/2. The other four impose actual coordinate poles at 2, 3, 7 and 13. Their positive coefficients test the algebra and sieve and are not asserted to be sums of two catalogue sixth powers. [Good-prime certificates](obstructions.json) · [Exceptional-prime certificates](bad-obstructions.json) · [Generator for the latter](bad.py) · [Independent checks](audit.py) · [Output](audit.txt)

## The final three fibres

For these rows, the map X=k²x, Y=k³y gives a minimal equation y²=x³+b. PARI/GP 2.17.2 returns matching lower and upper rational ranks, and all three rational torsion groups are trivial.

| Catalogue row | T | k | b | Rank |
|---:|---:|---:|---:|---:|
| 196 | −8192667132 | 6 | −621479580886602828 | 1 |
| 304 | 500756828292 | 42 | −19735210565220492 | 2 |
| 510 | 1380615462918 | 6 | −17649065337484105861803 | 1 |

On each elliptic curve over the indicated finite fields, enumerate all points. If x≠0 is finite, the inverse map gives z,w and the sixth-power condition is tested directly. The point at infinity and the points with x=0 represent poles of z and w on the plane cubic. Indeed z−w=12T/X and z+w=Y/(3X). At x=0 one has Y²=−432T² and thus Y≠±36T in good characteristic. At infinity, x and y have pole orders 2 and 3. The leading-unit criterion at these points is the same cube test on 2T/D used above. Allowing a pole whenever this necessary condition holds is sufficient to prove exclusion.

For row 196 take P=(4462237,9393008885). Its reduction at 5 is not twice any point. Since the rational group has rank one and no torsion, P spans it modulo 2. At 139 neither of the rational classes 0,P modulo doubles can contain an allowed reduction. For row 510 take P=(26846643,41236443648). Its reduction at 5 is not three times any point. Thus P spans the rational group modulo 3. At 7 the allowed multiples nP modulo triples require n≡0 or 1, while at 37 they require n≡2. This excludes all rational points on both fibres, with no generator-height assumption.

For row 304, PARI's two explicit quartic covers form a basis of the 2-Selmer group. Every rational point gives a class in this group. Each cover gives a cubic-curve point from y²=R(x) using (A(x)/y²,B(x)/y³). We verify B²=A³+bR³, that each quartic is smooth at 31 and 877, and that A and R have no common root at either prime. A finite-field point on a cover gives a representative of its class in E(𝔽ₚ)/2E(𝔽ₚ), because translation on the cover induces translation by double the corresponding curve point on E. The signs of the chosen representatives are immaterial modulo doubles. At 31 the two cover points can be (2,17),(19,17) and the only compatible combination is (0,0). At 877 one can use (101,9),(20,46) and the compatible combinations are (0,1),(1,0). No global class survives. [PARI rank verifier](gap-ranks.gp) · [Ranks and torsion](gap-ranks.txt) · [PARI cover verifier](check-covers.gp) · [Cover data](covers.jsonl) · [Finite-group operations](mw.py) · [Final sieve](final-mw.py) · [Output](final-mw.txt) · [PARI algorithms](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ell2cover)

## Reproduction

Use Python 3 with SymPy and PARI/GP 2.17.2. Run these commands in this directory with the linked input catalogue in its sibling directory.

~~~sh
python3 fibres.py
python3 bad.py
python3 audit.py
gp -fq -s 256M gap-ranks.gp
gp -fq -s 128M check-covers.gp > covers.jsonl
python3 final-mw.py
~~~
