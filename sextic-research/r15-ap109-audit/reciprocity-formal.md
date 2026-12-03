# The explicit Hilbert reciprocity obstruction on AP45

**Verdict.** The element a=−121θ²−3438θ−767 gives a direct Hilbert reciprocity contradiction. On the smooth projective genus-109 covering C the same expression defines an algebraic 2-torsion Brauer class whose local invariants sum to one half at every adelic point. This eliminates the AP45 target through its previously certified covering descent. A Brauer class lying on the underlying genus-ten progression curve itself would require a separate descent argument.

## Arithmetic of the constant

The characteristic polynomial of a is X³−6459X²+5863275X−5612161. It has no negative or zero root, and K is totally real. Thus a is totally positive and its norm is 5612161=(23·103)². Since a is integral, the only prime ideals at which a has nonzero valuation lie over 23 or 103. Reducing θ's cubic and a there gives valuation one at the quadratic prime over 23 and at two linear primes over 103, and zero at the other factors. The exponents follow from the norm once these factors have been identified.

At the unique prime over 3, θ≡0, so a≡1 and Hensel gives a square. At 2 the explicit trial square b=1+3θ+θ² satisfies

    a−b²=−1056−4872θ−792θ² ∈ 8O_K.

The trial root is a unit since Nm(a) is odd. The error has valuation at least 3v(2)>2v(2b), so strong Hensel proves a square at every dyadic completion. Positivity disposes of all real places.

## Local invariants

Write J for the tangent scalar on local primitive integral coordinates as in [the tangent proof](formal-review.md). If p is odd, v(a)=0, and its residue is square, the Hilbert symbol is +1. If its residue is nonsquare the symbol is (−1)^{v(J)}. When v(a)=1 and v(J) is even, the symbol equals the quadratic character of the residue of the unit part of J, since all factors involving v(J) cancel in the tame-symbol formula.

| Place | Calculation of the sum of local invariants over K above p |
|---|---|
| 2, 3 and infinity | Zero by the explicit square or positivity above. |
| 5 | Both residues of a are nonsquare. The minimum valuations of the two tangent-point triples are −3 at the linear prime and zero at the quadratic prime. The sum is one half. |
| 19 and 22713910537 | At every prime a has unit square residue. The sum is zero. |
| 3391 | Only the ramified prime, with θ≡1440, has nonsquare residue. The tangent base has no denominator there and γ is a unit, so the sum is zero. |
| 740945129 | Precisely the two γ-unit primes have nonsquare residue; the tangent minimum is zero at both. At the remaining prime a is a square. The sum is zero. |
| 23 | The quadratic prime is the only place of odd valuation of a. Its unit-normalized tangent character is necessarily nonsquare. The sum is one half. |
| 103 | The primes with θ≡1,14 are the two places of odd valuation. The two tangent characters have opposite signs. The sum is one half. |
| All other primes | Both a and the conic coefficients are units, the tangent base is integral, and the tangent parity lemma gives even valuation. The sum is zero. |

The independent calculation uses rational power-basis arithmetic, ordinary finite-field factorization, residues in finite fields of degree one or two, and simple-root lifting. At the quadratic place at 5 it recovers the valuation of each tangent coordinate from its exact rational norm and the independently computed valuation at the linear place. [Script](../r15-ap109-formal-audit/reciprocity.py) · [Local certificates](../r15-ap109-formal-audit/reciprocity.json)

For a genuine control take d=1,z=2, β=θ+2, γ=(2−4θ)/β⁶, h=β³, and tangent base (u,T)=(2/β³,−2/β³). Then J=16θ/β³. Since Nm(β)=−4, the support outside 2,3 of J's ideal is empty. At 23 and 103 the above a gives local invariant one half at each. All other invariants are zero, as reciprocity requires of a genuine point. Thus the control exercises two nontrivial local symbols. The primitive AP45 data add a third nontrivial symbol at 5. [Control](../r15-ap109-formal-audit/planted.py)

## A global class on the covering

Let x=d/z be the rational function on C. On the dense open z≠0 put H=h/z, and in K(C) take

    J₀=2ux−2θT−2γH,       A=Cor_{K(C)/Q(C)} (a,J₀).

Here H=wβ³/(z Nm(β)). The class is unchanged if another rational homogeneous gauge is used: multiplying J₀ by r∈Q(C)* adds the class (Nm(a),r)=0 by the projection formula. On the dense open where all components are defined this also justifies computing with primitive p-adic pairs rather than always setting z=1.

Over K the map C_K→Q to the smooth conic Y²−2θZ²−2γW²=0 is given generically by [Y:Z:W]=[2x:1:H]. It extends everywhere by properness of Q and smoothness of the source curve. The linear form ℓ=uY−2θTZ−2γW cuts the divisor twice the K-point P₀=[u:T:1]. The linear sections Y,Z have no common zero on Q, so [Y:2Z] is a morphism to the x-line. On the conic the function ℓ/Z has divisor 2P₀ minus the pole divisor of x. Pulling back shows

    div(J₀)=2 φ*(P₀)−(x)_∞

where the second divisor is the pullback to K of the rational pole divisor on C. Thus any odd valuations of J₀ along horizontal divisors occur with parity given by a divisor defined over Q.

For each closed point D of C, the constant-field extension C_K→C is finite étale. The residue of A at D is the product of residue corestrictions of a^{ord_{D'}J₀} over D' above D, modulo squares. Their product is Nm_{K/Q}(a) raised to the multiplicity of (x)_∞ at D, hence a square in κ(D). This establishes unramifiedness even at the zeros and poles omitted by the original formulas. Purity for a smooth curve puts A in Br(C)[2]. It vanishes geometrically because a becomes a square over the algebraic closure.

At each rational place p the invariant of a corestriction from K⊗Qp is the sum of the component invariants, with no extra residue-degree weights. If the tangent value is rescaled by r∈Qp*, the added local class is (Nm a,r)=0. On the dense open the preceding table therefore gives the local evaluation at all source points. At an exceptional point use continuity of evaluation of an unramified class and density of the complement of finitely many closed points in the local topology of a smooth curve; the value stays the same. The local sum on every adele is 1/2+1/2+1/2=1/2 in Q/Z. In particular C(A_Q) is nonempty by the prior local-solubility certificates, while C(A_Q)^{A} is empty.

## Testing descent to the genus-ten AP curve

There is an explicit split quaternion (a,b) over K, where b=2θ. The two displayed rational power-basis triples s,t in the verifier satisfy s²−at²=b exactly. Put B=2ux−bT and L=u−2Tx, so J₀J₀′=bL² and J₀+J₀′=2B. The identity

    Nm_{√a}(J₀+(s+t√a)L) = J₀²+2sLJ₀+bL² = 2J₀(B+sL)

shows that A is the pullback of the rational-parameter expression Cor(a,2(B+sL)). This expression does not itself extend to the smooth underlying genus-ten AP curve D. The linear factor over K has a simple zero at ρ=(bT−su)/(2(u−sT)). Direct power-basis comparison shows ρ generates K, so its three conjugates are distinct. At the closed point of the rational x-line defined by ρ, only the K-rational factor x−ρ in the constant extension contributes. Its residual corestriction has degree one, giving the squareclass of a in K.

On D the residual equation at ρ is w⁶=G(ρ), where G(x)=((1−x)⁶+1+(1+x)⁶)/N. Since ρ is real and G(ρ)>0, the cover of the x-line is unramified here. Consider the closed point determined by the positive real sixth root w. The degree of K(w)/K(√G(ρ)) is one or three: the real cubic equation W³=√G(ρ) either has its unique real root in the latter subfield of ℝ, or is irreducible there. Thus a square in K(w) must already be a square in K(√G(ρ)), where a becomes a square precisely when a or G(ρ)/a is square in K. The element a has an odd valuation above 23. For the second option, at the simple root θ≡2 mod 13 the reductions are ρ=5, a=11, G(ρ)=12 and G(ρ)/a=7, a nonsquare. Hence the nontrivial residue persists on D at this closed point.

This establishes the geometric distinction for this specific representative. Another Brauer class on D, or another expression differing by a class in the kernel of pullback to C, is outside this obstruction calculation. [Exact norm identity and ramification check](../r15-ap109-formal-audit/rational-descent.py)
