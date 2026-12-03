# Brauer groups of four degree-two K3 quotients on 437 ternary sextic fibres

For each row (F,A,B) of [seeds.jsonl](seeds.jsonl), put N=(F⁶−A⁶−B⁶)/42⁶. The projective surface of interest is

    Vₙ : x⁶+y⁶+z⁶=Nt⁶.

The first row is (310385,235298,75087), with N=131944506981915861938433. The earlier local search establishes that the affine equations x⁶+y⁶+z⁶=N for all 437 rows have points at every place. The result here is that all four coordinate-cubing K3 quotients, even used together with their **entire** Brauer groups, admit a common orthogonal adelic point lifted from Vₙ. The existence of a rational point of Vₙ remains open.

## The four maps and their Brauer groups

One map sends (x,y,z,t) to (x,y,z,w=Nt³) on the double plane

    Q₀ : w²=N(x⁶+y⁶+z⁶).

One can also omit x, y or z. Omitting z, for example, gives (x,y,t,w=z³) on

    Q_z : w²=−x⁶−y⁶+Nt⁶.

The other two choices permute the variables. For every row, Br(Q₀)/Br₀ is (Z/2)³ and the group for each Q_i is Z/2. The following three quaternion classes generate the group on Q₀, with cyclic permutation of (i,j,k)=(x,y,z),

    Bᵢ=(N,(j²+k²)/i²).

The generator on Q_i pulls back to the same class on Vₙ as Bᵢ because the two denominators differ by a square. Gvirtz-Chen, Loughran and Nakahara give these unramified classes in Proposition 2.2(2). The finite certificates below show independence and completeness. [Gvirtz-Chen, Loughran and Nakahara, arXiv:1910.06257](https://arxiv.org/abs/1910.06257)

## Completeness of the groups

Each N has a prime q>7 with v_q(N) coprime to 6. The factorization and primality certificates are checked by [verify.py](verify.py).

- **Transcendental part.** Apply Proposition 8.14 of the same paper, which computes Galois invariants in the geometric Brauer group. For Q₀ the product of coefficients is N³. Its quotient by 16 is not a rational cube, by its 2-adic valuation. Also −N³ is negative and −N³ is not −3 times a rational square, by the odd valuation at q. The 5- and 7-primary possibilities would require a cube after multiplication by 5 or division by 7, respectively, which the corresponding valuation excludes. For Q_i the product is N. Its valuation at q is coprime to 6, excluding each exceptional class in the proposition for ℓ=2,3,5,7. Higher primes never contribute. Hence Br=Br₁ on all four quotients.
- **Splitting field.** Use K₀=Q(s,ζ) with s³=2 and ζ a primitive twelfth root. This field is unramified outside 2,3. The indicated q implies [K₀(⁶√N):K₀]=6 by the ramification index, and [K₀(√N):K₀]=2. Thus the automorphisms of K₀ can be lifted fixing the new radical. The generators on K₀ are s↦ζ⁴s fixing ζ, and ζ↦ζ⁵, ζ↦ζ⁷ fixing s. On the surface w²=X⁶+Y⁶+Z⁶ the Picard group has the integral basis D₁,…,D₂₀ in Corn and Nakahara, Theorem 2.1. Their §3.1 gives the fields of definition. [Corn and Nakahara, arXiv:1710.11116](https://arxiv.org/abs/1710.11116)
- **Galois actions.** On Q₀ the additional generator acts by the deck involution w↦−w. For Q_z identify the untwisted coordinates as X=ζx, Y=ζy, Z=⁶√N t, W=w. The first K₀ generator changes s alone. For ζ↦ζᵏ the pullback of a conjugated basis divisor has X and Y scaled by ζᵏ⁻¹. The additional generator scales Z by ζ². These substitutions give all the required Galois actions on the basis.
- **Integral lattice computation.** [picard.py](picard.py) computes the intersection matrix M for the twenty basis divisors and the matrix P of intersections against their conjugates. Every action matrix M⁻¹P has integer coefficients and preserves M. Each divisor is the graph of a cubic f over a line or a conic h=0. Two different base curves h=0 and k=0 give intersection length from the homogeneous ideal (h,k,f−g). To see why degree five suffices, choose over the algebraic closure a linear form L missing all the points of h=k=0. The graded ring R=F[X,Y,Z]/(h,k) of this finite projective complete intersection has stable Hilbert function by degree deg(h)+deg(k)−2≤2. Trivializing by L identifies its pieces in degrees 2 and 5 with the finite affine coordinate algebra on L≠0. The quotient of the latter by f−g is therefore computed exactly as R₅/(f−g)R₂. For identical base curves, a component has self-intersection −2, and its intersection with the opposite component is deg(h)²+2. Intersection pairings are preserved by specialization on the smooth proper untwisted surface at p=109 or 157. The divisor equations define flat graph divisors and smooth lines or conics there. Both primes split K₀; the selected reductions and all Galois actions are computed on the untwisted model. The runs agree and recover det M=−432.
- **Cohomology.** Vertically stack the four matrices g−I giving the coboundary map d:P→P⁴ for the integral Picard module P. The subgroup of 1-cocycles is saturated in P⁴, as the relators impose integral linear equations with torsion-free target. Finite-group cohomology vanishes rationally in degree 1, so the torsion of the cokernel of d is exactly H¹(G,P). Smith normal form gives (2,2,2) for Q₀ and (2) for Q_z. In both cases the invariant Picard rank is 1. The Hochschild–Serre injection Br₁/Br₀→H¹(G,P) now bounds the full groups. The independent classes seen in the next step reach those bounds.

## Joint local evaluation

For each row the certificate gives an odd prime p>3 of odd valuation in N and eight pairs (y,z) in Fₚ. Each has xyz≠0 with x=1 and 1+y⁶+z⁶=0 modulo p. The z-derivative 6z⁵ is nonzero, so each point lifts to 1+y⁶+z⁶=N over Qₚ. All arguments y²+z², 1+z² and 1+y² are units. The sign of the Hilbert symbol (N,u)ₚ for any such unit u equals its Legendre symbol because vₚ(N) is odd. The eight rows realize all joint sign choices in {±1}³. This proves that the three classes on Q₀ are independent modulo constants and that the single class on each Q_i is nonconstant.

Take any existing adelic point of Vₙ. Each of the three classes has nonzero evaluation at only finitely many places. Varying only its p-component supplies whichever three signs make all global sums vanish. All four quotient Brauer groups thus give no obstruction simultaneously. This argument concerns the images of the four quotient groups inside Br(Vₙ); it does not compute Br(Vₙ) itself.

## Reproduction

Python 3 with SymPy runs the Picard computation. PARI/GP provides the proving primality test used in the local-data verification.

    python3 picard.py
    BRAUER_PRIME=157 python3 picard.py
    python3 verify.py

[First matrix check](picard-109.txt) · [Second matrix check](picard-157.txt) · [Local check](verification.txt) · [Finite points](masks.jsonl) · [Factorizations](factors.jsonl) · [Local search routine](generate.gp)
