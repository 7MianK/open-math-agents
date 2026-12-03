# Infinitely many pairwise nonisomorphic genus-four Hasse-principle failures

Let

    N₀ = 208046977573376723867948053995139524954,
    C_N : N y⁶ = 2(t²+27)²(t²+33).

There is a positive-density set of primes ℓ for which the **smooth projective normalization** of C_(N₀ℓ²) has a point over every completion of ℚ and no rational point. For distinct selected primes these genus-four curves are not isomorphic over ℚ. This is a theorem about the balanced quotient. A general coefficient N₀ℓ² is not assumed to have a representation as a two-term residual from the original five-to-one problem. Two explicit certified prime parameters, of 201 and 202 decimal digits, are included. [Prime examples](sample-primes.json)

## Choosing the primes

Put g(x)=1+x⁶+(1+x)⁶. Let S contain every prime through 400 and every prime factor of N₀. Choose a reduced residue class a modulo M by the simultaneous conditions

    a ≡ 1 mod 8,     a ≡ −1 mod 9,     a ≡ −1 mod 11,
    a ≡ 1 mod p      for every other odd p in S.

Here M is the product of the indicated pairwise coprime moduli. Take primes ℓ≡a mod M splitting completely in the splitting field L of g. Then ℓ>400, ℓ∤N₀, and ℓ≡2 mod 3.

For f(u)=u³+15u²+15u+33, one has 32g(x)=f((2x+1)²). The cubic f is irreducible by the rational root test, with discriminant −33·96². Its splitting field is S₃ with quadratic subfield ℚ(√−33). The identity

    (u²+24u−33)² + 2112u = (u+33)f(u)

places a square root of each cubic root in this field, because −2112=(8√−33)². Thus L is precisely the cubic splitting field. The maximal abelian subfield of L is ℚ(√−33), of conductor 132. Since 132 divides M, the intersection L∩ℚ(ζ_M) is exactly ℚ(√−33). The prime-discriminant factors −4, −3, −11 of −132 give the character values +1, −1, −1 on a, respectively. Their product is +1. The identity on L and the cyclotomic automorphism a therefore agree on the intersection. Their pair gives a central element of the compositum's Galois group. Chebotarev gives natural prime density 1/(3φ(M)) for the choices of ℓ.

## Local points on the source and its quotient

Write B_N for the smooth plane sextic which homogenizes g(x)=Nw⁶. The seed factorization is

    N₀ = 2·3·19·4133·2901853·152165341780302253658069989.

The verifier proves primality of all the factors and checks N₀·42⁶=(A+B)⁶−A⁶−B⁶ with (A,B)=(3012957,143061184). For p=2,3 it finds an integral x for which g(x)/N₀ is a unit congruent to 1 modulo 8 or 9, respectively, and hence a local sixth power. At each 5≤p≤400 it verifies a simple zero of g or a nonzero sixth-power value of g/N₀. For the three factors of N₀ above 400 it checks simple roots of g explicitly. These lift by Hensel. At a simple zero the smooth local branch also gives nearby points with w≠0.

For p∈S the factor ℓ is a local cube. This follows from the unit congruences, including ℓ≡−1 mod 9 at 3; at 2 every odd unit is a cube. Thus ℓ² is a local sixth power and the source twists are locally isomorphic. At ℓ itself, complete splitting gives a simple root of g modulo ℓ. At every remaining prime p>400, the plane sextic is smooth of genus ten and its reduction has at least p+1−20√p>0 projective points. Indeed the discriminant of g is −2⁶3⁷11³, and its leading coefficient is 2. Smoothness gives a local lift. The real source has points since N>0.

To obtain the quotient, take three rational or local signed bases s₁,s₂,s₃ of sum zero, and divide them by the sixth-power scale on the source so that their sixth powers sum to N. Set u=−∑_{i<j}sᵢsⱼ, v=−s₁s₂s₃ and choose a sign for their Vandermonde product d. The identities are

    2u³+3v²=N,          d²=4u³−27v²=22u³−9N.

On the affine part put t=d/v, y=2u/v. Conversely, u=(t²+27)/y², v=2(t²+27)/y³, d=tv. These maps give precisely the displayed equation for C_N; the rational map from the smooth projective source to the smooth projective quotient extends everywhere by properness. Over the algebraic closure, the degree-six Kummer cover of the t-line has two branch zeros of order 2 and two of order 1. Infinity has order −6. Riemann–Hurwitz gives 2g−2=−12+2·4+2·5=6, so g=4.

## The balanced source has no rational point

With K=32N let E_N be Y²=X³+15KX²+15K²X+33K³. The base computation gives rank bounds [1,1] and trivial torsion, with the cubic class and unit data certified unconditionally by PARI. The change (X,Y)↦(ℓ²X,ℓ³Y) identifies E_(N₀) with E_(N₀ℓ²) over ℚ. [Reproducible rank and primality certificate](seed.gp)

For completeness, a source point would force rank at least two. Normalize its signed bases at 19 so all are integral and at least one is a unit. The sixth-power sum has valuation congruent to v₁₉(N)=1 modulo six and vanishes modulo 19. A zero base in the residue field would give the sum 2a⁶, while two equal bases would give 66a⁶. Both are nonzero. Thus the three squared bases are distinct nonzero residues. Their elementary symmetric function e₂=∑_{i<j}sᵢsⱼ is also a unit, since e₂=0 would make their cubes all equal and their sixth-power sum nonzero.

The three rational values uᵢ=(sⱼ−sₖ)²/sᵢ²=−3−4e₂/sᵢ² are therefore distinct modulo 19. The elementary identity sᵢ⁶f(uᵢ)=32∑sⱼ⁶ gives three rational points of E_N with abscissae Kuᵢ and makes uᵢ the three roots of f modulo 19. Let ρⱼ be their distinct Hensel lifts. The usual rational 2-torsion characters over ℚ₁₉ send a point to the square classes of X−Kρⱼ. Their valuations modulo two are group homomorphisms. For i≠j the valuation of K(uᵢ−ρⱼ) is odd. The remaining valuation is even since the three factors multiply to the square Y². None vanishes over ℚ by irreducibility of f. Hence the three images have patterns (0,1,1),(1,0,1),(1,1,0), spanning dimension two. Since E_N has no rational 2-torsion, its rational rank must be at least two, contrary to the certificate. Points with sixth-power scale zero are impossible over the reals; a vanishing signed base would force N to be twice a rational sixth power, also impossible at 19.

## Every hypothetical rational quotient point lifts

At t=∞ a rational point of C_N would give (y/t)⁶=2/N in its residue field, impossible because v₁₉(N)=1. At finite rational t the right side is strictly positive, so y≠0 and the inverse formulas give v≠0. The cubic X³−uX+v has discriminant d². A reducible cubic of square discriminant splits over ℚ, including the repeated-root case. Indeed a distinct residual quadratic has square discriminant after removal of the rational-root difference factor. A repeated root of a rational cubic is rational. If it splits, the three roots have sum zero and sixth powers summing to N, giving a balanced source point.

Otherwise the cubic defines a cyclic cubic field F and its roots are conjugates of an element b with trace zero and Tr(b⁶)=N. A ramified prime p≠3 in a cyclic cubic field is totally and tamely ramified, and p≡1 mod 3. Write r=v_F(b) in the normalized ramified valuation. A generator of tame inertia acts on the leading graded residue by multiplication by ωʳ for a primitive cube root of unity ω. If 3 divides r, the three leading terms agree, contradicting trace zero in characteristic p≠3. The three leading terms of the sixth powers always agree. Their sum has valuation exactly 6r, giving vₚ(N)=2r≡2 or 4 modulo six. Such a tame ramified prime cannot occur: N₀ is squarefree and the only new prime of valuation 2 is ℓ≡2 mod 3.

By Kronecker–Weber, the only nontrivial cyclic cubic field unramified away from 3 is ℚ(ζ₉)⁺. An order-three character of 3-power conductor factors modulo 9 by the structure of (ℤ/3ᵏ)ˣ. The prime 2 is inert in this field because 2 has order three modulo 9 up to sign. At the inert prime, divide b by a rational power of 2 to obtain an integral unit. Its reduction α in 𝔽₈ is nonzero and has trace zero. Then α³+α+1=0, since α⁴+α²+α=0. Its inverse α⁶ satisfies X³+X²+1=0 and has trace 1. Therefore v₂(Tr(b⁶)) is a multiple of six, contradicting v₂(N)=1. The irreducible case is excluded, finishing the global argument.

## The curves are pairwise nonisomorphic over ℚ

The genus-four curve has a nonconstant map to the elliptic curve

    H_N : Y²=X³+108N,       (X,Y)=(−6u,18v).

This follows directly from 2u³+3v²=N and extends to the projective models. It induces an elliptic quotient of the Jacobian. For N=N₀ℓ² the indicated integral elliptic model has discriminant −432(108N)² of valuation 4 at ℓ. Discriminant valuations of isomorphic Weierstrass models differ by a multiple of 12, so H_N has bad reduction at ℓ. If the genus-four Jacobian had good reduction then its elliptic quotient would have good reduction by Néron–Ogg–Shafarevich. Hence the Jacobian has bad reduction at ℓ.

For ℓ′≠ℓ, the coefficient N₀ℓ′² is a unit at ℓ. The branch points above t²+27=0 and t²+33=0 are distinct modulo ℓ and the ramification is tame. The normalized cover has good reduction: étale locally at a branch section with order e=1 or 2, take a sixth root of the unit factor and normalize y⁶=sᵉ, whose branches have covers s=τ^(6/gcd(6,e)). Away from the branch sections the map is étale, including at infinity after replacing y by y/t. This gives a smooth proper model and its Jacobian has good reduction at ℓ. The Jacobians, hence the genus-four curves, cannot be ℚ-isomorphic.

## Verification

Run from this directory with Python 3, SymPy and PARI/GP 2.17.2. The default verifier reruns all primality, rank, finite-field splitting, and local seed tests. The optional search regenerates the two sample parameters deterministically. [Verifier](check.py) · [Reference output](verification.txt)

~~~sh
python3 check.py --gp gp
python3 check.py --gp gp --find-samples
~~~
