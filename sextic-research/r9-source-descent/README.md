# The Brauer group of the original 437 diagonal sextics

For each of the 437 specified positive integers $N$, let $X_N/\mathbf Q$ be the **original smooth projective surface** $x_0^6+x_1^6+x_2^6=Nx_3^6$. The integral lattice computation gives
\[
 \operatorname{Br}(\bar X_N)^\Gamma=0,\qquad
 \operatorname{Br}(X_N)/\operatorname{Br}_0(X_N)
 \simeq \mathbf Z/6\oplus(\mathbf Z/2)^2.
\]
Here $\Gamma$ is the absolute Galois group of $\mathbf Q$. Three quaternion classes and one class of order three pulled back from known quotients generate the group. The [joint local evaluations](../r8-cubic-brauer/README.md) then give $X_N(\mathbf A_\mathbf Q)^{\rm Br}\ne\varnothing$ on all 437 surfaces. The adelic points can be chosen in the affine chart and with positive real coordinates. Rational solubility remains open. The geometric rank and character computations concern the surface over the algebraic closure; they agree for every twist. The arithmetic conclusions below use the supplied factorizations and local certificates.

## Integral lattices of the source surface

Write $F$ for the untwisted Fermat surface with four positive coefficients, $h$ for a hyperplane, and $\zeta$ for a primitive sixth root satisfying $\zeta^2-\zeta+1=0$. The diagonal coordinate scalings form $G=\mu_6^4/\mu_6$. Let $u_i$ scale $x_i$. Pham's lattice presentation, in its integral projective version, identifies the primitive lattice $P=h^\perp\subset H^2(F(\mathbf C),\mathbf Z(1))$ with the group ring $\mathbf Z[G]$ modulo the four sums $\sum_{j=0}^5u_i^j$. In this presentation complex conjugation on **Tate-twisted** cohomology sends $u_i$ to $u_i^{-1}$ and fixes the generator 1. This convention fixes the sign in the computation of geometric Brauer invariants. [Gvirtz–Skorobogatov, author manuscript, formulas (13) and (14), pp. 12–13](https://www.ma.imperial.ac.uk/~anskor/qua_full.pdf#page=13)

Over $\mathbf Q(\zeta)$ the characters of $P$ are the quadruples $k=(k_0,k_1,k_2,k_3)$ with each $1\le k_i\le5$ and $\sum k_i\equiv0\bmod6$, each once. There are 105. Their sum as ordinary integers determines which space they belong to. The 85 of sum 12 span the primitive algebraic subspace. The 20 of sum 6 or 18 span the transcendental subspace. Complex conjugation of coefficients pairs $k$ with $6-k$. Store one member using the basis $1,\zeta$; the self-conjugate quadruple $(3,3,3,3)$ needs one integer. This gives a faithful rational embedding and two sets of coordinates denoted $A,T$. [Auel–Böhning–Graf von Bothmer, Proposition 2.10 and §3](https://arxiv.org/pdf/1306.6798#page=7)

The columns of the evaluation matrix $\binom AT$ are the values of all 216 monomials $u_1^{i_1}u_2^{i_2}u_3^{i_3}$ with $0\le i_j<6$. **Their integral span is the entire primitive lattice** because the group ring surjects integrally onto $P$, and the character embedding is injective on this torsion-free module. Hence the entire primitive algebraic lattice has coordinates $A\ker_{\mathbf Z}(T)$; the entire transcendental lattice has coordinates $T\ker_{\mathbf Z}(A)$. These are intersections with rational subspaces inside the actual $P$. The script uses PARI's saturated integer kernel and then computes the column Hermite normal form of each image. Their ranks are 85 and 20. This computation uses all 216 generators and includes divisor classes beyond the obvious lines. [PARI/GP reference for matkerint and mathnf](https://pari.math.u-bordeaux.fr/dochtml/html/Vectors__matrices__linear_algebra_and_sets.html)

The primitive algebraic lattice has codimension one in $\operatorname{Pic}(\bar F)$. A line $\Lambda$ of hyperplane degree one completes it integrally: subtracting $(D\cdot h)\Lambda$ makes any divisor primitive. In the group-ring model
\[
 6\Lambda=h-c,\qquad
 c=(1-u_0)^{-1}\Big(\sum_{j=0}^5(u_0u_1)^j\Big)
   (1-u_2)^{-1}\Big(\sum_{j=0}^5(u_2u_3)^j\Big).
\]
Thus $c(k)=36/((1-\zeta^{k_0})(1-\zeta^{k_2}))$ when $k_0+k_1=6$, and zero otherwise. It vanishes on all transcendental characters. In coordinates scaled by six the basis matrix for the complete Picard lattice is the block matrix with first column $(1,-c)$ and remaining columns $(0,6A\ker_{\mathbf Z}T)$, using an integral basis of the latter primitive image. The first coordinate is the hyperplane degree. [Gvirtz–Skorobogatov, author manuscript, Proposition 2.5](https://www.ma.imperial.ac.uk/~anskor/qua_full.pdf#page=17)

## Arithmetic generators and the action on every twist

Set $E=\mathbf Q(\zeta)$ and let $D=u_3$ be the rotation of the last coordinate. Over $E$, the twist from $F$ to $X_N$ is given by adjoining $\sqrt[6]{-N}$. Consequently an untwisted Galois action on $F$ and the corresponding action on $X_N$ differ by an integral power of $D$. This holds over all of $\mathbf Q$ as a cocycle, including for complex conjugation. [Gvirtz–Skorobogatov, author manuscript, Remark 2.7](https://www.ma.imperial.ac.uk/~anskor/qua_full.pdf#page=18)

Every one of the 437 factorizations has at least two distinct $q>3$ with $\gcd(v_q(N),6)=1$. Their number per row ranges from two to eight. Given a coefficient prime $\ell$, choose one with $q\ne\ell$. The Fermat surface has good reduction at $q$ and its untwisted $\ell$-adic action is unramified there by smooth proper base change. The cyclotomic field $E$ is also unramified there. The sixth-root extension is totally and tamely ramified over a local field containing $\mu_6$ because its valuation has denominator six. The twisted action of inertia therefore supplies $D$ (up to choosing its generator) on the full $\ell$-adic lattice. On the Picard group this same argument at one allowable $\ell$ yields $D$ on the integral lattice, since its action on a free lattice is faithful after tensoring with $\mathbf Z_\ell$. [Proved input factorizations and verification](../ternary-brauer-r8/verification.txt)

Write $C$ for complex conjugation of the **untwisted** model and $B_p$ for its geometric Frobenius at a prime over $p\equiv1\bmod6$. For $\ell\ne p$ take any Frobenius lift in the absolute Galois group of $E$. On $X_N$ it acts as $D^jB_p$, with an unspecified $j$; since $D$ is present, $B_p$ is available separately. No good reduction of $X_N$ at $p$ is needed. Likewise the untwisted $C$ is available after removing its twist factor.

For a primitive sixth-power residue character $\psi:\mathbf F_p^\times\to\mu_6$, the precise eigenvalue on character $k$ is
\[
 b_p(k)=\frac{\psi(-1)^{k_0}}p
     \sum_{\substack{r+s+t=1\\rst\ne0}}\psi(r)^{k_1}\psi(s)^{k_2}\psi(t)^{k_3}.
\]
This is the **weight-zero** eigenvalue on $H^2(1)$. The exponent $k_0$ in the prefactor is important. It is the correction published in the later paper's footnote 1. Equivalently it comes from changing the three variables to turn $x_1+x_2+x_3=-1$ into a sum equal to 1. The script uses both choices $p=7$ and $p=19$ in separate complete calculations. [Gvirtz–Skorobogatov, Frobenius formula and twisting](https://www.ma.imperial.ac.uk/~anskor/qua_full.pdf#page=18) · [Gvirtz-Chen–Skorobogatov, §6, footnote 1](https://arxiv.org/pdf/2305.08632#page=27)

These three transformations generate the twist's Picard image. Indeed the untwisted Picard field is $L=\mathbf Q(\zeta_{12},\sqrt[3]2,\sqrt3)=\mathbf Q(\zeta_{12},\sqrt[3]2)$, by Proposition 6.3(ii) for $d=6$. The extension $L/E$ is cyclic of degree six: the quadratic twelfth-root extension and the cubic Kummer extension are disjoint. For either $p=7,19$ we have $p\equiv7\bmod12$ and $2^{(p-1)/3}\not\equiv1\bmod p$. Thus either Frobenius has order six on $L/E$, and $C$ supplies the other coset over $\mathbf Q$. All twisted Picard actions are products of untwisted actions and powers of $D$. Conversely, the inertia argument places $D,C,B_p$ in the twist image. The 3-generator description follows with no assumption that $N$ is a unit at $p$. The lattice output supplies an additional valid upper-bound argument even using only containment of this subgroup: its rational invariant space has rank one and is the hyperplane line, already fixed by the full group. [Gvirtz-Chen–Skorobogatov, Proposition 6.3](https://arxiv.org/pdf/2305.08632#page=28)

## Algebraic and transcendental parts

For the Picard lattice $M$ and its finite Galois image $H$, $H^1(\Gamma,M)=H^1(H,M)$ because a continuous homomorphism from the kernel to the torsion-free discrete $M$ vanishes. Let $d:M\longrightarrow M^3$ stack $D-1,C-1,B_p-1$. The embedded subgroup of cocycles in $M^3$ is saturated: its defining relator relations are linear equations with values in the torsion-free $M$. It spans the rational image of $d$, because positive-degree cohomology of finite groups with rational coefficients vanishes. Thus the torsion subgroup of the cokernel of $d$ gives $H^1(H,M)$ exactly. Column/row transposition leaves the nonzero Smith factors unchanged. Both primes give rational invariant rank one and nontrivial Smith factors $6,2,2$. The Hochschild–Serre edge sequence injects $\operatorname{Br}_1(X_N)/\operatorname{Br}_0(X_N)$ into this group.

Let $T_F$ denote the integral transcendental lattice above. The Kummer sequence and unimodular Poincaré pairing identify $\operatorname{Br}(\bar X_N)\{\ell\}$ with $\operatorname{Hom}(T_F\otimes\mathbf Z_\ell,\mathbf Q_\ell/\mathbf Z_\ell)$, with contragredient Galois action and trivial target. The requisite torsion-freeness holds for this smooth hypersurface (Lefschetz gives trivial fundamental group; the exponential sequence and universal coefficients give torsion-free Picard group). Thus an invariant functional annihilates the images of $D-1$, $C-1$, and $B_p-1$ for $\ell\ne p$. The integral coinvariants of the first two transformations have Smith torsion $\mathbf Z/2$ and rank zero. Adding the columns of $p(B_p-1)$ gives the **zero integral quotient**, independently for $p=7,19$; both act integrally after clearing only that displayed denominator. For $\ell=p$ use the other prime, or use the first two transformations alone. Hence there is no Galois-invariant geometric Brauer class of any prime order. This proves $\operatorname{Br}=\operatorname{Br}_1$ directly on the source. [Gvirtz–Skorobogatov, formula (9)](https://www.ma.imperial.ac.uk/~anskor/qua_full.pdf#page=9)

For completeness, the three order-two classes on $X_N$ have representatives
\[
 \left(N,\frac{x_j^2+x_k^2}{x_i^2}\right)
 \quad ((i,j,k)\text{ cyclic in }(0,1,2)).
\]
With $j^2+j+1=0$, the order-three class can be represented by
\[
 \operatorname{Cor}_{\mathbf Q(j)/\mathbf Q}
 \left(\frac{x_0^2+jx_1^2}{x_0^2+x_1^2},N\right)_j.
\]
Here corestriction is at the function-field level. Unramifiedness follows from their construction on the smooth projective quotients and pullback.

The existing pullbacks give 24 independent classes modulo constants, since the joint evaluations cover all eight quadratic sign patterns and all three cubic values simultaneously at a single prime for each $N$. A nonzero character of this product cannot give constant evaluation. This matches the order-24 cohomological upper bound; no identification of individual Smith basis vectors with explicit classes is needed. Start with an adelic point and change only its component at this prime to cancel all four global invariant sums. This proves nonemptiness of the Brauer–Manin set of the full smooth projective surface. The local certificates have $x_0=x_3=1$; previously certified affine points at the other places and a positive real point can be used. [Joint residue witnesses and proof](../r8-cubic-brauer/README.md) · [Colliot-Thélène–Wittenberg, Proposition 2.1](https://arxiv.org/abs/0911.3539) · [Gvirtz-Chen–Loughran–Nakahara, Proposition 2.2](https://arxiv.org/abs/1910.06257)

Finally the geometric étale fundamental group of this smooth projective hypersurface in $\mathbf P^3$ is trivial by the Lefschetz theorem. Every finite étale group torsor thus comes from the ground field, and twisting by its inverse supplies a section. Pullback along that section preserves Brauer orthogonality. Hence finite étale descent with Brauer–Manin imposes no stronger condition on these **projective** surfaces. The affine chart can be treated separately as follows. [SGA 2, Exposé XII, Corollaire 3.5](https://arxiv.org/abs/math/0511279)

## The affine equation and finite étale descent

Let $U=X_N\setminus D$, where $D$ is the smooth genus-ten Fermat curve $x_0^6+x_1^6+x_2^6=0$ in the hyperplane $x_3=0$. Then $U(\mathbf A_\mathbf Q)^{\operatorname{Br}(U)}\ne\varnothing$, including points with positive real coordinates. This conclusion uses the entire affine Brauer group, although its finite quotient by constants is not enumerated here.

Indeed, over the algebraic closure a unit on $U$ has divisor supported on the single irreducible $D$. Its class is a multiple of the hyperplane $h$, of infinite order, so this divisor vanishes and the unit is constant. The divisor localization sequence gives $\operatorname{Pic}(\bar U)=\operatorname{Pic}(\bar X_N)/\mathbf Zh$. This is a free finitely generated lattice because pairing with a line sends $h$ to one. As its Galois action factors through a finite group, $H^1(\Gamma,\operatorname{Pic}(\bar U))$ is finite. Hochschild–Serre bounds $\operatorname{Br}_1(U)/\operatorname{Br}_0(U)$ by this group.

Geometric purity for the smooth divisor gives an exact sequence
\[
0\longrightarrow\operatorname{Br}(\bar X_N)
 \longrightarrow\operatorname{Br}(\bar U)
 \longrightarrow H^1_{\rm et}(\bar D,\mathbf Q/\mathbf Z).
\]
The right-hand group's Galois invariants are finite. To see this, take any good prime $r>3$. For each $\ell\ne r$ smooth proper base change identifies the integral $H^1$ action on the curve with good-reduction Frobenius. Its eigenvalues have complex absolute value $\sqrt r$ in the geometric Frobenius convention, and its integral characteristic polynomial $P_r$ is independent of $\ell$. In particular $P_r(1)\ne0$. Since the integral curve cohomology in degrees one and two is torsion-free, the fixed subgroup on $H^1(\bar D,\mathbf Q_\ell/\mathbf Z_\ell)$ has order dividing the $\ell$-part of $|P_r(1)|$; using the inverse Frobenius gives the same conclusion away from $r$. A second good prime handles $\ell=r$. The already proved vanishing $\operatorname{Br}(\bar X_N)^\Gamma=0$ now gives finiteness of $\operatorname{Br}(\bar U)^\Gamma$ and hence $\operatorname{Br}(U)/\operatorname{Br}_0(U)$. [Cohomological purity and the Brauer group, Colliot-Thélène–Skorobogatov, §§3.6–3.7](https://www.imo.universite-paris-saclay.fr/~jean-louis.colliot-thelene/BGgroup_book.pdf) · [Deligne, La conjecture de Weil I](https://www.numdam.org/articles/10.1007/BF02684373/)

Lift generators modulo constants to finitely many classes. They generate a finite subgroup $B$ of $\operatorname{Br}(U)$ because the Brauer group is torsion. The adelic point already obtained in the affine chart is orthogonal to $B\cap\operatorname{Br}(X_N)$. Harari's formal lemma produces an adelic point in $U$ orthogonal to all of $B$, preserving any prescribed finite set of components, including the positive real point. Constants pair trivially by reciprocity. This argument allows the finite places of nonintegrality to change. It does not construct a rational point or prove the existence of an integral one. [Harari, Méthode des fibrations et obstruction de Manin, Corollaire 2.6.1](https://www.imo.universite-paris-saclay.fr/~david.harari/articles/duke.pdf) · [Modern adelic formulation, Theorem 12.6.3](https://www.imo.universite-paris-saclay.fr/~jean-louis.colliot-thelene/BGgroup_book.pdf#page=264)

Over $\mathbf C$ the affine equation is the global fibre of the homogeneous polynomial $x^6+y^6+z^6$ above a nonzero value. Homogeneity identifies it with the Milnor fibre up to homotopy: radial rescaling identifies it with the corresponding fibre of the map $f/|f|$ on the sphere complement. The singularity at zero is isolated and its Jacobian algebra has dimension $5^3=125$. Milnor's bouquet theorem gives a wedge of 125 two-spheres. Thus $\pi_1^{\rm et}(\bar U)=1$ by Riemann existence, and the affine finite étale–Brauer set also equals the nonempty affine Brauer–Manin set. [Milnor, Singular Points of Complex Hypersurfaces, §§5–6, 9](https://press.princeton.edu/books/paperback/9780691080659/singular-points-of-complex-hypersurfaces)

## Reproduction

From this directory run the following with Python 3 and PARI/GP (the local fallback executable is detected for this workspace).

~~~sh
python lattice.py --p 7
python lattice.py --p 19
~~~

The calculation uses integer rings, exact rational arithmetic, saturated integer kernels, and Smith and Hermite normal forms. [Source](lattice.py) · [Frobenius at 7](lattice-7.txt) · [Frobenius at 19](lattice-19.txt) · [Prior local verification](../r8-cubic-brauer/audit.json)

An independent implementation reconstructed Frobenius by directly counting all 216 diagonal twists over each of the two finite fields and Fourier-inverting their point counts. It also constructed the full rank-106 cup-product lattice and computed both orthogonal sublattices by integral kernels. It obtained determinant $-1$ for the full lattice and absolute discriminant $2^{40}3^{30}$ for both Picard and transcendental lattices, in agreement with Auel–Böhning–Graf von Bothmer, Remark 3.5. Its three Smith results agree at both primes. [Independent source](../r9-source-audit/check.py) · [Independent results](../r9-source-audit/results.txt)
