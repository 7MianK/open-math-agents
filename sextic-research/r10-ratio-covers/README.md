# All 30 remaining short directions are impossible at every rational scale

On the 437 normalized ternary surfaces x⁶+y⁶+z⁶=N, any positive rational solution has the following necessary condition: **each of x/y, y/z and z/x has reduced height greater than 50**, with height max(numerator,denominator). The stronger previous bound of 300 for the first seed still applies. This is a restriction on 437 fixed surfaces, not a solution of the full five-to-one problem. The earlier census covered all directions through height 50 and retained 92; its quadratic-field descent eliminated 62. The final 30 pairs of seed and direction have 106 remaining element representatives in ../r9-free-ratio-descent/lifts.jsonl. This calculation excludes all of those representatives.

| Further argument | Newly eliminated representatives | Newly completed seed–direction pairs |
|---|---:|---:|
| Complete projective congruence checks | 20 | 4 |
| Rational rank-zero Mordell quotient | 42 | 12 |
| Two Mordell 2-Selmer groups matched to the same cubic forms | 44 | 14 |
| Total | 106 | 30 |

In particular, **86 smooth projective genus-28 curves are everywhere locally soluble and have no rational point**. Opposite representatives or related rows can produce isomorphic curves; 86 counts the indicated covers with multiplicity and makes no claim that their isomorphism classes differ.

## Simultaneous cube, cube and square cover

Put H=U⁶+V⁶=d h² and v=z/t, with x=Ut, y=Vt. The normalized equation is v⁶+H=Nw⁶ where w=1/t. The existing representative list in Q(√−d) describes α=v³+h√−d as βγ³ with β=(A+B√−d)/b. Write e³=Norm(β)/N, with e a positive rational. The real and imaginary cubic forms R and I are the coefficients of (A+B√−d)(u+v₁√−d)³. Required in a primitive projective direction [u:v₁] are cubes of b²R and (hb)²I and a square of num(e)den(e)(u²+dv₁²). These are precisely the forms in the existing lift.py. In this discussion the subscript on v₁ distinguishes the covering coordinate from the physical third-base ratio v.

The corresponding cover of the projective line has degree 18. Over an algebraic closure each cubic has three simple roots and the quadratic has two. The three branch sets are disjoint: in the coordinates l=u+v₁√−d and m=u−v₁√−d, R and I are nonzero scalar multiples of β₊l³±β₋m³, and the quadratic is proportional to lm. The two order-three characters and the order-two character are geometrically independent by their separate simple branch points. Six cubic branch points contribute 6·12 and two quadratic points contribute 2·9 to Riemann–Hurwitz, giving genus 28. For the coefficients in this list A,B are nonzero; infinity is unramified. Over a good prime the same tame description gives a smooth projective reduction.

Taylor expansion on projective p-adic disks separates the valuations and unit power classes of the three forms. The 20 local obstructions were independently rechecked by enumerating all primitive projective directions modulo 3⁸, 13⁴, 13⁵ or 19⁴, as recorded in audit-local.txt. For the 86 survivors, witnesses in local-bad.json give actual Qₚ points at the exceptional primes over 6HN, the representative denominator and the norm scale e. Primes where common factors of the cubic coefficients occur are included by Norm(β)=Ne³. The audit reevaluates the three powers directly at these rational projective arguments. local-good.json gives a point modulo every remaining prime through 3136, with zero values admissible because the reductions are smooth there. At larger good primes the Weil bound p+1−56√p is positive. The real forms have cube roots and the quadratic is positive, proving real solubility.

## Two small-cubic-field quotients

Every point with v,w finite and v≠0 gives simultaneous points on

    E₁: Y²=X³+HN³,  (X,Y)=(Nv²,N²w³);
    E₂: Y²=X³+H²N³, (X,Y)=(NH/v²,N²H(w/v)³).

Their two-division fields involve cube roots of H, independent of the large multiplier N. The rank computation in quotient.py for the 26 locally surviving seed–direction pairs finds a quotient of rank zero and trivial torsion for 12 pairs. The output is the lower bound, upper bound, Cassels pairing rank, number of returned nontorsion points and torsion order. Only upper bound zero is used for the rank exclusions. PARI documents its 2-Selmer rank and Cassels pairing rank, and the resulting upper bound, as unconditional. [PARI ellrank documentation](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellrank)

The remaining 14 pairs were evaluated by the full 2-Selmer group of each elliptic quotient. ell2cover supplies generating two-coverings with explicit maps. A return of r independent generators permits indexing global classes by masks of r bits. The script clears common polynomial denominators by replacing (H₀,A₀,B₀) with (m²H₀,m²A₀,m³B₀); this preserves the cover maps X=A₀/y²,Y=B₀/y³. It verifies the polynomial map identity for every recorded covering. At a good prime p, for each rational root e of the cubic defining E, use the quadratic character of X−e. At X=e substitute f′(e) and at infinity take the trivial character. This is the usual 2-descent character, trivial on 2E(Fₚ). An affine point on each basis covering gives a representative signature that applies to its entire image. Add signatures to obtain those of all masks. Omitting unavailable basis specializations at a prime can only weaken the test.

At the same prime enumerate physical residues v, including zero and infinity. Require v⁶+H to belong to N times the sixth powers and compute the two simultaneous signatures. If β is an integral unit in the quadratic algebra, matching α modulo cubes in each nonzero residue component filters the residues for this element representative; at a split zero only the nonzero component is checked. For a pole of v, α is a cube up to a principal unit, since its leading term v³ is a cube. Unusable representative reductions retain all candidate residues. Intersect the permitted pairs of global 2-cover masks from all selected primes. Every remaining set is empty, using primes at most 433.

For F=4352099, U:V=3:4, each quotient has rank exactly one. The two representatives numbered 0 and 7 yield the same short certificate. At 11 the possible pairs of classes are (0,0) and (0,1); at 19 only (0,0) remains, and at 127 it is excluded. These genus-28 curves have points at all completions. The other 13 pairs have analogous replayable lists.

The independent audit bypasses the quadratic algebra cube-symbol test. It directly enumerates the three covering forms on every point of the residue projective line and every choice of actual cubic roots r,i, then substitutes the physical ratio v=h r/i, including poles. All recorded mask intersections agree exactly. For the planted positive point (1,44/5,117/5), both known conjugate representative classes retain the same nonempty pair of global labels (3,6).

Over the rationals the branch case R=0 would mean v=0 and H/N being a rational sixth power. The case I=0 would require 1/N to be a rational sixth power from the leading coefficient, and Q=0 is impossible on the real projective line. The supplied factorizations show N and N/H each have a prime exponent not divisible by six in all relevant cases. Thus the global exclusions cover the complete smooth projective curves. The original positive-ratio application only needs affine points with R,I nonzero.

## Verification

Run the scripts with Python 3 and SymPy, with PARI/GP installed at the configured path. From this directory use local_joint.py, local_bad.py and good.py for the three local stages; quotient.py for rank records; and coupled.py 500 for the complete global sieve. coupled.py reuses the independently written elliptic specialization routines in ../r10-elliptic-selmer/sieve.py, and the original quadratic representatives in ../r9-free-ratio-descent. Each coupled-F-U-V.json contains the two-cover maps and decisive finite-field sets, with no need for network access. Run audit.py local for exhaustive obstruction rechecks and local witness verification, audit.py for direct simultaneous-cubic-form verification, and control.py for the positive planted control. The exploratory 3-isogeny upper bounds in selmer.py are not used in the result.
