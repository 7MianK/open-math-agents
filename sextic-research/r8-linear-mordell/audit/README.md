# The marked-prime restrictions on the Mordell–Weil multiplier

Let coprime positive A,B satisfy F=A+B and allow the other three summands arbitrary rational denominators. Write them as a positive rational multiple of a primitive integer triple and call the sum of sixth powers of that triple σ. Put H=1−(A/F)⁶−(B/F)⁶. Thus H/σ is a rational sixth power.

The hypotheses imply that F is a unit at p=2,3,7 and exactly one of A,B is divisible by each p. Indeed a sum of three sixth powers of integers with at least one p-adic unit has valuation 0 or 1 at 2 and 3, and valuation 0 at 7. Thus the three rational summands are locally integral there. Modulo 8, 9 and 7, respectively, the full equation permits just one unit summand, and F=A+B places it among A,B. Write kₚ for the one of A,B divisible by p. At 3 and 7, lifting the exponent in F⁶−(F−kₚ)⁶ gives v₃(k₃)≥5 and v₇(k₇)≥6.

## The global point

Set Q=6(A⁴+B⁴)+15AB(A²+B²)+20A²B², s=(A−B)/F. The identities 8Q/F⁴=s⁴+16s²+31 and Q/6=(F²v/12)² give the square case v²=3(s⁴+16s²+31). The resulting point (x,y)=(3s²,3sv) lies on

    E : y²=x³+48x²+279x.

Cremona's allgens row for 98208j1 gives the full free generator (19,36) and torsion generator (16,0) on the translated model X=x+16. Thus E(Q)=ZP⊕⟨T⟩, P=(3,36), T=(0,0). The 2-isogeny square-class homomorphism has values 3 on P and 279≡31 on T, modulo nonzero rational squares. Since the target x has class 3, its point must be nP with n odd and no T component. Here s≠0 since equal coprime A,B would have even F. The cases n=±1 force s²=1 and a zero summand. [Generator and torsion data](https://www.lmfdb.org/EllipticCurve/Q/98208/w/2)

## Formal neighborhoods

Use t=−x/y near the identity and Eᵢ={vₚ(t)≥i} there. The reductions and exact rational multiples in controls.gp give the following information. In the last column, the moduli for the four rows are 8, 9, 7 and 223, respectively.

|p|first m with mP in E₁|vₚ(t(mP))|normalized unit of t(mP)|
|--:|--:|--:|--:|
|2|2|2|1|
|3|12|1|1|
|7|10|2|2|
|223|54|1|152|

At 7, x−3=−12AB/F² has valuation at least 6. Hence the point agrees with εP modulo 7⁶ for one sign ε. For this good odd prime the order of P modulo 7⁶ is 10·7⁴=24010, by the logarithm on the formal group. Thus n≡ε mod 24010.

At 3 one has v₃(x−3)≥6. Writing f(x)=x³+48x²+279x, note f′(3)=594 of 3-adic valuation 3. Thus v₃((y−36)(y+36))=v₃(x−3)+3. For the choice ε with v₃(y+ε36)=2, subtraction of εP gives a slope of valuation 2−v₃(x−3). The resulting point is in E₄, with v₃(t((n−ε)P))=v₃(x−3)−2. Since 12P first enters E₁ and its formal parameter has valuation 1, n≡ε mod 324.

At 2, choose ε≡n mod4, so R=(n−ε)P has parameter t of valuation j=1+v₂(n−ε)≥3. The translation formula on this integral model is

    x(εP+R)=3+72ε t+594t²+O(t³),   with integral higher coefficients.

It follows that v₂(x−3)=3+j. Hence v₂(k₂)=2+v₂(n−ε)≥4. Since F and U=F−k₂ are odd and k₂ is divisible by 4, v₂(F+U)=1. Lifting the exponent gives v₂(F⁶−U⁶)=v₂(k₂)+1≥6. Thus n≡ε mod8. The signs at 2 and 3 must agree modulo 4, giving n≡ε mod648.

The three exact valuations of the nonunit bases are

    v₂(k₂)=2+v₂(n−ε₂),   v₃(k₃)=1+v₃(n−ε₃),   v₇(k₇)=2+v₇(n−ε₇).

At 223, the 38 sixth residues have no zero-sum triple beyond (0,0,0). Since 54 divides 324, n≡ε₃ mod54. The same translation formula, with 72 and 432 both units at 223, gives

    v₂₂₃(H)=1+v₂₂₃(n−ε₃) > 0.

Here H=−(x−3)(x²+48x+279)/864. The ternary anisotropy forces this valuation to be divisible by six, so v₂₂₃(n−ε₃)≡5 mod6. In particular 223⁵ divides n−ε₃, with the sign at 3. This also follows if the three additional bases are allowed finite denominators at 223.

## Units without computing the coordinates of nP

For p=2,3,7 take ε as above, m from the table and k=(n−ε)/m. Let t₀=t(mP). Substituting k t₀ for the true formal parameter of (n−ε)P preserves its unit modulo 8, 9 or 7. Indeed the formal logarithm is t+(48/3)t³+…; it is congruent to t to that relative precision on E₂ at 2, E₁ at 3, and E₂ at 7. The formal differential has integral power-series coefficients and is even, so the omitted logarithm term of degree j has coefficient of valuation at least −vₚ(j). This justifies the substitution both before and after multiplication by k.

Since x is close to 3, the unit contribution of (x²+48x+279)/432 is 1 modulo the relevant modulus. The normalized unit of H is therefore that of −36ε k t₀, with the following single correction. At p=2 and v₂(k t₀)=4, multiplication by 5 accounts for the term 594t². The ratio of the quadratic term to the first term is ε·(33/4)t. Its residue modulo 8 is 4 in this case, and zero at every larger admissible valuation.

The exact integer implementation in marked.py tests the unrestricted three-term possibilities or the specific residue of σ. At 2, the normalized unit is 1 or 3 modulo 8 when v₂(H)≡0 mod6, or 1 mod4 when v₂(H)≡1. At 3, the corresponding unit is 1 or 2 mod9 in valuation class 0, or 1 mod3 in valuation class 1. At 7, v₇(H)≡0 and the unit is one of 1,2,3. Using just these three primes, the least absolute multiplier permitted by all the conditions is 15,558,479. This finite local bound can be combined with conditions at other primes.

The catalogue's 189 assignments with Q=6z⁶ all meet the square hypothesis. Their counts by (v₂σ,v₃σ) are (0,0):72, (0,1):41, (1,0):52 and (1,1):24. They represent 172 distinct ratio triples. The valuations of H at 2, 3 and 7 equal those of k₂,k₃,k₇ plus 1, 1 and 0, respectively. This determines their required residues modulo 6. The lesser bounds using valuations alone are listed in [marked-results.txt](marked-results.txt). The stronger unit test for any individual shape additionally requires H/σ to be a local sixth power at all three primes.

Run `gp -q -f controls.gp` and `python3 verify_marked.py` from this directory. The second command reads the earlier assignment table under `../../two-linear/`. [Exact point checks](controls.txt) · [Unit and assignment verifier](verify_marked.py)

The same computation gives a fixed-ratio refinement at 223. Write k=(n−ε₃)/54 and a=v₂₂₃(k), where a≡5 mod6. The unit of H modulo 223 equals −36ε₃·152·(k/223ᵃ). For a primitive triple σ is a unit there, so the 37th power of the ratio of these two units must be 1 modulo 223. This is implemented as `matches223(n,sigma)`. For an unrestricted triple all 222 nonzero residue classes occur as sums of three sixth powers.
