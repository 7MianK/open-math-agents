# The three dual 3-coverings for arithmetic-progression entry 45

For \(N=16829761372931924273\), put \(A:y^2=x^3-3391N^2\), and let \(B:y^2=x^3+10173(3N)^2\) be its 3-isogenous companion. We obtain three explicit everywhere locally soluble ternary cubics for the dual covering. Both full 3-Selmer groups have dimension exactly two. On \(A\) the kernel of localization at all primes of bad reduction has dimension one. These statements leave the rational solubility of the original ternary cubic \(T_\gamma\) open.

## Removing the rational scalars and the cubic-field unit

The [preceding dual norm transformation](../r13-ap-cubic/torsor/DUAL.md) gives the torsor
\[
  \operatorname{Norm}_{L/\mathbf Q}(M-\eta B')=C V^3,\quad
  f(\eta)=\eta^3-\eta^2-2716798806\eta-54668111641344=0,
  \quad C=3^2 5^2 17^2\cdot22713910537 .
\]
The relevant labels are elements of \(L^*/(\mathbf Q^*L^{*3})\). Multiplying a representative by a rational number and a cube gives an isomorphic trace cubic by rescaling its input. The norm transformation orders the two large primes as \(p=740945129\) and \(q=22713910537\).

Every global unit of \(L\) is a rational number times a cube in \(L\). Indeed \((p)=\mathfrak p^3\), and the previously proved class group order is prime to three. Hence \(\mathfrak p=(\pi)\). The unit \(p/\pi^3\) is a noncube at the degree-one prime over 3, since \(p\equiv5\pmod9\). The field has signature \((1,1)\) and hence unit rank one, with torsion \(\{1,-1\}\). This unit generates the global unit group modulo cubes. Its class is represented by \(p\), a rational number. This argument uses neither a fundamental-unit height calculation nor a conditional class-number bound.

For a primitive pair \((M,B')\), outside the index primes \(2,3,5,17\) and the target prime \(q\), the valuations of \(M-\eta B'\) are divisible by three. If a prime ideal above \(l\) divides the element then \(B'\) is a unit and \(M/B'\bmod l\) is a root of the defining polynomial. Dedekind factorization at \(l\) selects a unique degree-one ideal for this root, including the case of a repeated factor at a ramified prime. The norm condition forces its exponent to be a multiple of three. At \(q\) the one degree-one prime has exponent 1 modulo 3 and the degree-two component has exponent zero.

The [finite index-prime calculation](patterns.gp) bounds the raw power-basis allocations as follows, using the prime ordering in that file.

| Rational prime | Valuations modulo 3 |
|---|---|
| 2 | \((0,0,0),(0,1,2),(0,2,1)\) |
| 3 | \((0,1),(2,0)\) |
| 5 and 17 | \((0,2,0),(1,0,1)\) |
| \(q\) | \((1,0)\) |

[Exact local valuation enumeration](patterns.txt)

All of 2, 3, 5, 17 and \(q\) are unramified in \(L\). Multiplication by the rational prime shifts each component valuation by one. Thus the two options at 3 coincide projectively, as do those at 5 and 17. At 2 the three options are pairwise distinct even after adding a common scalar. If two elements have the same valuations modulo three after the indicated rational adjustments, their quotient has ideal a cube. As the class group has no 3-torsion, the quotient is a cube times a unit. The unit argument finishes the identification. In particular, the 48 entries surviving the earlier wild-place sieve represent at most three labels. A direct enumeration at 3 through \(3^7\), including the norm unit condition, is also recorded. [Wild-place data](deep3.jsonl)

## Explicit models and local certificates

[representatives.gp](representatives.gp) gives three specific quadratic polynomials \(g_i\) in \(\eta\). Using ideal factorization alone, it verifies their complete valuation types, distinguishes their three dyadic classes, and checks that \(\operatorname{Norm}(g_i)/C\) is a rational cube. [Exact label check](representatives.txt)

For every class take
\[
  D_i:\quad\operatorname{Tr}_{L/\mathbf Q}
       \big(g_i h^3/f'(\eta)\big)=0,\qquad [h]\in\mathbf P(L).
\]
By interpolation, the trace is precisely the coefficient of \(\eta^2\) in \(g_i h^3\). Writing \(g_i h^3=M-\eta B'\) and \(V=\sqrt[3]{\operatorname{Norm}(g_i)/C}\,\operatorname{Norm}(h)\) defines the rational degree-three map to the dual torsor. Conversely, a rational point on that torsor selects one of the three labels; absorbing its rational multiplier into the homogeneous projective coordinates gives a rational point on the corresponding \(D_i\). There is no point with \(V=0\), since \(L\) is a field and \(\eta\) is irrational.

[models.gp](models.gp) computes the ten coefficients in explicit rational bases, together with the exact minimal Weierstrass equation of each Jacobian. All three give \(B\). The [smaller models](minimal.jsonl) include the coordinate changes; their ternary discriminants agree with the minimal discriminant. Their coefficients have at most eight decimal digits. [Original ternary forms and bases](models.txt) · [Integral transformations](minimize.py)

For each of the three curves, we give a primitive integral Hensel witness at each of \(2,3,5,17,3391,p,q\). The independent check uses only integer arithmetic for the inequalities \(v_l(F)>2v_l(\partial_i F)\). It also computes the Macaulay resultant of the three partial derivatives and verifies that these are the only primes where the equation could have bad reduction. At every other prime the smooth genus-one reduction has a finite-field point by the Hasse bound; Hensel's lemma lifts it. The real point follows from odd degree. Thus **all three** labels survive every completion. [Hensel witnesses](local.txt) · [Independent verifier](verify.py) · [Resultants and verification](verified.txt)

## Full Selmer groups and the remaining pairing

Write \(\phi:A\to B\) for the 3-isogeny. Both isogeny Selmer groups have dimension at most one by the [two quadratic descents](../r13-ap-selmer/README.md). The original plane cubic and our three dual lifts give everywhere local points on both nonidentity isogeny classes. Their nontriviality follows already from unequal valuations modulo three, over 2 in the imaginary quadratic field and over \(p\) in the real quadratic field. Thus each isogeny Selmer group has dimension one. Neither elliptic curve has rational 3-torsion, as follows from the 3-division polynomial. The exact isogeny sequence identifies the image of the full 3-Selmer group in the complementary isogeny Selmer group with the radical of the alternating Cassels–Tate pairing on that group. An alternating form on a one-dimensional space vanishes. Hence both full 3-Selmer groups have dimension two. [Van Beek and Fisher, introduction, equation (2)](https://arxiv.org/abs/1711.02432)

The nontrivial real quadratic class maps injectively into \(\operatorname{Sel}^{3}(A)\). It is a local cube at all places over \(2,3,3391,q\). At \(p\) its two valuations are 1 and 2. However \(A(\mathbf Q_p)[3]=0\): at abscissa zero \(-3391\) is a quadratic nonresidue, while the other 3-torsion abscissas would have cubes of valuation two. At this prime away from 3 the local group consequently satisfies \(A(\mathbf Q_p)/3A(\mathbf Q_p)=0\). Thus this global Selmer element vanishes locally at **all** bad primes of \(A\). Conversely the explicit lift \(T_\gamma\) maps to the complementary nontrivial isogeny class, which has noncube Kummer image at 2 and 3, so its localization at either place is nonzero. This proves the exact one-dimensional kernel assertion. [Local cubic power tests](pairing-support.gp) · [Results](pairing-support.txt)

The two one-dimensional isogeny Selmer generators lie on different elliptic curves. The alternating pairings on those individual groups cannot distinguish rank zero from positive rank. The full pairing on the two-dimensional group of **one** curve is required for a 3-primary obstruction. The cubic nonresidue of the dual generator is confined to one bad rational prime, but evaluation with a pushout function must also control any good primes introduced by its normalization. The computations here supply both isogeny lifts and the explicit local data. They do not evaluate this full pairing. A separate PARI 2-descent on the large pure-cubic 2-division field did not finish.

Reproduce with PARI/GP and Python with SymPy.

```sh
gp -fq patterns.gp
gp -fq representatives.gp
gp -fq models.gp > models.txt
python3 minimize.py > minimal.jsonl
gp -fq local.gp > local.txt
python3 verify.py
gp -fq pairing-support.gp
```
