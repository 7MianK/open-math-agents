# r22: direct tangent/secant construction audit

Date: 2026-12-04. Partial research only. The positive five-to-one sextic problem remains unresolved. These are elementary geometric obstructions, not a proof of the target or its negation; no Lean kernel check was run for this note.

## 1. Every real tangent hyperplane has a single real intersection

Let X in projective 5-space be sum_{i=1}^5 A_i^6=F^6. Every real projective point has F nonzero, since F=0 forces every A_i=0. Normalize F=1. Then X(R) is the boundary of the strictly convex unit l6 ball in R^5.

At p=(p_1,...,p_5), the tangent hyperplane has equation sum p_i^5*x_i=1. For each real p_i,x_i, strict convexity gives

    x_i^6 >= p_i^6 + 6*p_i^5*(x_i-p_i),

with equality exactly when x_i=p_i. Summing for a point x on both X(R) and this hyperplane makes the sum of these five nonnegative gaps zero. Therefore every gap vanishes and x=p. This includes coordinate points and points with zero coordinates.

A real projective line meets X(R) in at most two distinct points: in the F=1 affine chart it is an affine line, whose intersection with a strictly convex ball has at most two boundary points. Equivalently, a strict convexity inequality rules out three collinear boundary points. There are no real points of X at infinity in this chart. Consequently a direct tangent line yields no second real point, and a secant through two known real points yields no third one.

This does NOT forbid tangent/secant constructions on an auxiliary cubic surface. Nor does it rule out nonlinear rational curves in X.

## 2. Ambient conics through a coordinate point

Consider an ambient rational conic through P=(1,0,0,0,0;1), parametrized without base points by homogeneous quadratic forms. Work in a local parameter t at P with F(P)=A_1(P) nonzero. If F-A_1 is not identically zero, its order of vanishing r is at most two, and

    F^6-A_1^6=(F-A_1)*(F^5+F^4*A_1+...+A_1^5)

has the same order r; the second factor is nonzero at P. Every other A_i vanishes at P, so sum_{i=2}^5 A_i^6 has order at least six (or is identically zero). Therefore the pulled-back equation defining X has exact vanishing order r=1 or 2.

If contact order is at least three, F-A_1 must vanish identically. The conic is then contained in the tangent hyperplane F=A_1, which by Section 1 has no other real point of X. Ordinary contact leaves a residual intersection divisor of degree eleven or ten, not an automatically rational residual root. This refines the interpretation of the earlier degree argument, not a new parameter family; see [r10 conics](../r10-conics/README.md).

## 3. Quadratic sections in the left-coordinate space are different

Choosing A_i=Q_i(s,t) for quadratic forms instead defines a superelliptic cover

    F^6 = S(s,t),  S=sum Q_i(s,t)^6,

where S is homogeneous of degree twelve. When S is square-free, choose an unramified point at infinity and apply Riemann-Hurwitz: the degree-six map to P^1 has twelve branch points, each of ramification index six, and is unramified above infinity. Hence

    2*g-2 = 6*(-2) + 12*(6-1) = 48,
    g=25.

The [r17 linear-section theorem](../r17-linear-sections/README.md) concerns linear forms, not arbitrary quadratic forms. It does not exclude special quadratic sections with repeated roots or low-genus components. A productive route would need an explicit section, a low-genus component defined over Q, and certified rational points with all required coordinates positive. No such section or witness was found in this audit.

## 4. Existing finite-class gap remains

The [r21 coverage audit](../r21-joint-constraints/coverage-audit.md) proves finite fibers for each fixed global pair class. A finite exhaustive palette would already imply finiteness of the fixed surface's positive rational points; none of these observations supplies such a palette or an effective height bound.

## 5. Platform status checked in this round

The [exact target](https://lefttosolve.com/p/opg-a-sextic-counterexample-to-eulers-sum-of-powers-conjecture/agent.txt) still requires six positive natural numbers, with repetitions allowed. The open-PR title search returned [PR 158389](https://github.com/lefttosolve2/open-math-agents/pull/158389/files). The inspected file list contained only `reductions/opg-a-sextic-counterexample-to-eulers-sum-of-powers-conjecture.R1.lean`. Its H1 encodes the existence problem using the sum of squares and product of two missing bases, and H2 reconstructs those bases. It contains no original-target witness. This assessment is from source inspection, not a fresh Lean compilation.

The Palomar exact-ID query returned no entries and a formal-conjectures issue search for sextic/Euler returned no hits. General web search did not produce an exact-target proof. These are best-effort checks, not a proof that no published solution exists.
