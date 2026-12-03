# The cubic field of the dual isogeny covering

The two isogeny Selmer computations on the Hessian pair give the two-dimensional upper bound on the full 3-Selmer rank recorded in the companion note. The nontrivial proposed dual class may be represented in $\mathbf Q(\sqrt{10173})$ by
$$A+B\sqrt D=73049655516952833754622306-724258581982766946131745\sqrt{10173}.$$
Its norm is $q^3$, with $q=-740945129$. Equating the irrational coefficient of $(A+B\sqrt D)(u+v\sqrt D)^3$ to $3Nw^3$ gives
$$Bu^3+3Au^2v+3BDuv^2+ADv^3=3Nw^3.$$
This is an alternative genus-one torsor, distinct from the ternary twisted model in the main README.

Let $t$ be a root of $T^3-3qT-2A$ and choose $\eta$ with
$$\eta^3-\eta^2-2716798806\eta-54668111641344=0,\qquad
t=(-62\eta^2+2016407\eta+112293678533)/17.$$
The norm of $Bu+(A+qt)v$ is $B^2$ times the binary cubic above. The factor $s=2016345+62\eta$ satisfies $st=34388566541\eta+957563299546797$, so multiplying by $s$ replaces the two linear coordinates by an invertible rational pair in the basis $1,\eta$. After removing a rational cube the torsor becomes
$$\operatorname{Norm}_{L/\mathbf Q}(M-\eta B')=3^2\,5^2\,17^2\cdot22713910537\;V^3,$$
where $L=\mathbf Q(\eta)$ has field discriminant $-3391\cdot740945129^2$ and power-basis index 510.

The class group of $L$ has trivial 3-primary part independently of large-discriminant class-number approximations. Its $S_3$ normal closure $S$ is cyclic cubic over $k=\mathbf Q(\sqrt{-3391})$. The discriminant identity $d_S=d_kd_L^2$ gives $\operatorname{Norm}_{k/\mathbf Q}(\mathfrak d_{S/k})=740945129^4$. The prime 740945129 is inert in $k$, so precisely one finite prime of $k$ ramifies in $S$. There is no real place. The ambiguous class-number formula now gives
$$|\operatorname{Cl}(S)^{\operatorname{Gal}(S/k)}|
=\frac{h(k)\cdot3^{1-1}}{[\mathcal O_k^*: \mathcal O_k^*\cap\operatorname{Norm}(S^*)]}.$$
The imaginary quadratic class number is 37. A nontrivial finite abelian 3-group acted on by a group of order 3 has nontrivial fixed points, so $\operatorname{Cl}(S)[3]=0$. Extension of ideals from $L$ to $S$ is injective on 3-torsion since its norm composite is multiplication by two.

The local fake descent tried so far leaves possibilities. Enumerating the two linear choices at the index primes and the quadratic component at 3 leaves 48 normalized coordinates at this stage. This does not give a zero rank or exclude rational points. A terminal obstruction would still be required before drawing either conclusion.
