# Eight everywhere locally soluble endpoint curves

Let F,C be positive coprime integers. Put S=F²+C², R=F⁶−2C⁶, M=2S and K=C²(F⁴+F²C²+C⁴)=(S³−R)/3. The affine equations are

    a²+b²+e²=S,     a⁶+b⁶+e⁶=R.

Writing x=S−a², y=S−b² and z=S−e² gives x+y+z=M and xyz=K. The squareclass descent in the neighbouring phase311 directory eliminates the eight rational fibres below, although each has an affine solution over every completion of Q.

| F | C | initial unordered global squareclass triples | last prime needed to empty the list (ascending sieve) |
|---:|---:|---:|---:|
|1081|840|5|43|
|1835|252|2|23|
|1975|168|5|13|
|2705|924|2|13|
|3125|2184|5|29|
|4177|840|5|19|
|4705|2772|5|29|
|4955|3864|5|31|

Run `python verify_els.py` in this directory. It checks the complete set of small and bad primes against certified prime factorizations, validates the modular witnesses and re-runs the squareclass sieve. The small certificates are in `els-certificates.json`. The printed counts appear in `els-verified.json`.

## Archimedean and small places

For each row S³/9<R<S³. On the open simplex A+B+D=S of positive reals the continuous function A³+B³+D³ ranges from S³/9 up to S³. Taking square roots gives a positive real solution.

If p divides C, normalize F=1 and put h=C/F. Set e=0, b=hu and a²=1+h²(1−u²). Substitution gives
[
u^2(1+h^2)(1+h^2-h^2u^2)=1+h^2+h^4 .
]
At u=1 the difference is −h⁴ and its derivative is 2(1+h²)(1−h²). Strong Hensel gives u≡1 mod p for odd p and u≡1 mod 8 for p=2. The resulting a² is a local square (at 2 it is 1 mod 8). The nonzero derivative also permits perturbation to nonzero e.

For p≡1 mod 4 with S a nonzero square modulo p, fix sufficiently small nonzero h and set a=1/h. The equation
[
(S-e^2)(Sh^2-1)(1+e^2h^2)=Kh^4
]
has a simple solution in e near a square root of S by Hensel. Then b²=h⁻²(−1+h²(S−e²)) is a square since −1 is a local square. This gives an affine solution.

Every remaining explicitly tested place comes with (a,b,e) modulo p. The Jacobian has rank two when two nonzero coordinates have distinct fourth powers (p>3), so Hensel applies on the complete intersection.

## Uniform argument at the other primes

Assume p does not divide 6SK(M³−27K)(S³−4K). The projective cubic xy(M−x−y)=K is smooth since its only possible singular affine value has all x,y,z equal, and its three points on the line at infinity are smooth. On this elliptic curve each of S−x, S−y, S−z has two distinct simple affine zeros over the algebraic closure. For x=S these zeros have y+z=S and yz=K/S, with discriminant (S³−4K)/S. The three sets are disjoint, as x=y=S would require z=0. Thus the three functions have independent squareclasses over the algebraic closure. The affine cover adjoining all three square roots is geometrically irreducible. More explicitly its coordinate ring is free of rank eight over the elliptic affine ring and its generic fibre is a degree-eight field, so it has no additional components.

Its projective closure is the intersection of degrees 2 and 6 in P³ and has arithmetic genus 25. The two equations have no common surface component, and the intersection at infinity is finite, so the smooth normalization has genus at most 25. An affine singularity would force equal fourth powers at all its nonzero coordinates. The normalized ratios R/S³ for such points are 1, 1/4 or 1/9: over the algebraic closure the nonzero squares differ only by sign, hence their sum equals k times one of them with k=±1, ±2 or ±3. These ratios are excluded by the good-prime assumptions, since S³−R=3K, 4R−S³=3(S³−4K), and 9R−S³=M³−27K.

There are six geometric points at infinity. Indeed at infinity the three squared coordinates sum to zero and the identity A³+B³+D³=3ABD makes one of them zero. At, for example, (a:b:e:h)=(1:±i:0:0), the quadric eliminates b. In the regular parameters (e,h) on the quadric, the sextic has initial form 3(Sh²−e²), giving two distinct tangent lines. Each point is an ordinary node, so at most twelve points of the normalization lie above infinity. For p≥2600, Hasse–Weil gives at least p+1−50√p>12 points on the smooth normalization. An affine smooth point therefore exists and lifts over Q_p. The certificates cover every smaller prime and every prime dividing the displayed bad product.

## Strong prime-support constraint

For coprime normalized endpoints with 42 dividing C, each prime p dividing F²±FC+C² must be 1 mod 12. Such p is coprime to 6FC. The ratio t=F/C over F_p is, up to sign, a nontrivial cube root of unity; hence p≡1 mod 3. Suppose p≡3 mod 4 and assume a local point. If any a,b,e has a denominator, clear the smallest p-valuation. Their leading squares A,B,D satisfy A+B+D=A³+B³+D³=0 in F_p with at least one nonzero. This forces ABD=0 and the other two squares to be nonzero opposites, contradicting p≡3 mod 4. All three must therefore be integral. Since p divides K, one of x,y,z vanishes modulo p, forcing S to be a square modulo p. But S/C²=1+t² equals the negative of a cube root of unity (hence the negative of a square), again impossible. This excludes even valuations of forbidden primes as well.
