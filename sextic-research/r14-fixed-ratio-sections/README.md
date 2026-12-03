# All rational sections after fixing the ratio of two sixth powers

**Theorem.** Fix any positive rational $r$, put $c=1+r^6$ and let $z$ be an indeterminate. On the smooth plane cubic over $\mathbf Q(z)$
$$C:\qquad U^3+c z^6 W^3=(1-c z^6)T^3,$$
every rational point is obtained by chords and tangents starting from $P=(1:-1:1)$. With $P$ as origin its Mordell–Weil group is infinite cyclic; the residual intersection with the tangent at $P$ generates it.

Consequently, at every rational $z_0$ with $0<c z_0^6<1$, no section specializes to a point for which $U/T$ and $W/T$ are both nonzero rational squares. This last assertion uses the 3-adic obstruction to the signed-seed chord and tangent orbit, since $c z_0^6=z_0^6+(r z_0)^6$. The theorem concerns points extending to rational sections. An individual fibre may have more rational points. [Signed-seed obstruction](../r14-double-transfer/segre-all-orbits.md)

## Four quotients of the base curve

Let $B$ be the smooth projective normalization of $w^3=1-c z^6$. Its genus is four. Over an algebraic closure the map to the $z$-line is a triple cover totally ramified at the six simple finite roots and unramified at infinity. Let $D$ be the constant smooth cubic $X^3+cY^3=1$. Following the base change, the map $(U:W:T)\mapsto(U/(wT),z^2 W/(wT))$ identifies $C$ with $D$. A section determines a rational map $B\to D$, which extends to a morphism. For a primitive cube root of unity $\zeta$ it satisfies
$$\phi\circ\sigma=\rho\circ\phi,\qquad
\sigma(z,w)=(z,\zeta w),\qquad \rho(X,Y)=(\zeta^{-1}X,\zeta^{-1}Y).$$
Conversely, this equivariance gives descent: the base change has degree three, and after adjoining $\zeta$ its invariant function field is the coordinate field of the $z$-line. For a map defined over $\mathbf Q$, the resulting section descends to $\mathbf Q(z)$. Take the rational flex $O=(1:0:1)$ as origin of $D$. Its Weierstrass model is $E_{-432c^2}$, where $E_h$ denotes $y^2=x^3+h$. Explicitly
$$x=\frac{12cY}{1-X},\qquad y=\frac{36c(1+X)}{1-X},\qquad
X=\frac{y-36c}{y+36c},\quad Y=\frac{6x}{y+36c}.$$

The following rational maps over $\mathbf Q$ give an isogeny from $J_B$ to the product of their four elliptic targets. In the column of differentials, use $dX/Y^2$ on $D$ and $dx/y$ on the short Weierstrass models.

| Target | Map | Pullback |
|---|---|---|
| $D$ | $q=(1/w,-z^2/w)$ | $2cz\,dz/w^2$ |
| $E_c$ | $(w/z^2,1/z^3)$ | $-2\,dz/w^2$ |
| $E_{c^3}$ | $(-cw,c^2z^3)$ | $2z^2\,dz/w^2$ |
| $E_{4c}$ | $(w^2/z^2,z^{-3}+cz^3)$ | $-2\,dz/w$ |

The four forms are independent since $1,z,z^2,w$ are linearly independent over the constants. The maps extend by properness, and after taking their induced Jacobian homomorphisms the product map has an isomorphism on cotangent spaces. Both sides have dimension four. The first map is the image of the marked section $P$.

## The isogeny test over the rationals

For nonzero rational $a,b$, a nonzero rational homomorphism $E_a\to E_b$ implies
$$b/a\in\mathbf Q^{*6}\ \cup\ (-27)\mathbf Q^{*6}.$$
Indeed a geometric scaling isomorphism $i_\lambda:(x,y)\mapsto(\lambda^2x,\lambda^3y)$ has $\lambda^6=b/a$. Composing its inverse with the proposed homomorphism gives a nonzero endomorphism of $E_a$. Its endomorphism ring over an algebraic closure is $\mathbf Z[\zeta]$, as for every complex elliptic curve of $j$-invariant zero, and all those endomorphisms are defined over $K=\mathbf Q(\zeta)$ because $(x,y)\mapsto(\zeta x,y)$ is. Galois equivariance over $K$ and the surjectivity of the nonzero endomorphism show $i_\lambda$ is defined over $K$. Hence $\lambda\in K$. Since $\lambda^6$ is rational, $\lambda/\bar\lambda\in\mu_6$. Multiplication by a sixth root of unity makes $\lambda$ rational or makes $\lambda/\sqrt{-3}$ rational, giving the two claimed classes. The same endomorphism calculation gives $\operatorname{End}_{\mathbf Q}(D)=\mathbf Z$.

As $c>0$, applying the negative alternative to the other three targets in the table gives the following necessary conditions to map to $D$:
$$16c\in\mathbf Q^6\quad(E_c),\qquad 16/c\in\mathbf Q^6\quad(E_{c^3}),\qquad 4c\in\mathbf Q^6\quad(E_{4c}).$$
They require $c=4v^6$ or $c=16v^6$ for some nonzero rational $v$. Write $r=a/b$ in lowest terms. The number $a^6+b^6$ is a 3-adic unit congruent to 1 or 2 modulo 9. If $a^6+b^6=k(bv)^6$ with $k=4$ or 16, then $bv$ is a 3-adic unit and the right side is 4 or 7 modulo 9. Thus all three homomorphism groups vanish.

## Integral factorization and descent

By the isogeny decomposition, for every nonconstant rational morphism $\phi:B\to D$ the pullback of an invariant differential is a scalar multiple of $z\,dz/w^2$. This holds even before imposing equivariance. The involution $\iota(z,w)=(-z,w)$ fixes that differential. The difference $\phi\circ\iota-\phi$ has zero differential and hence is constant in characteristic zero. At the rational fixed point $(0,1)$ its value is zero. Therefore $\phi$ actually factors through $q$ over $\mathbf Q$. Indeed the invariant function field is $\mathbf Q(w,z^2)$ and $q$ identifies it with $\mathbf Q(D)$ by $w=1/X$, $z^2=-Y/X$. Constant maps factor as well.

Write $\phi=\psi\circ q$. Since $q$ is surjective and intertwines $\sigma$ and $\rho$, descent means $\psi\rho=\rho\psi$. Relative to $O$, any rational self-morphism of $D$ is $\psi(R)=[n]R+S$ with $n\in\mathbf Z$ and $S\in D(\mathbf Q)$. Write $\rho(R)=uR+C_0$, with $C_0=\rho(O)$. Its linear part $u$ is a primitive cube root endomorphism: $\rho$ has order three, has fixed points at geometric infinity, and is not the identity. The three distinct points $O,C_0,\rho^2(O)$ are collinear flexes on $Y=0$. Thus $3C_0=0$, $\rho^2(O)=-C_0$ and $uC_0=C_0$. Commutation now reads
$$(1-u)S=(1-n)C_0.$$
Multiplication by $1-u^2$ gives $3S=0$. The rational 3-torsion is trivial. In this plane flex embedding, the 3-torsion is exactly the flex locus, cut out by $XYT=0$. The only rational flex on $Y=0$ is $O$. A rational flex on either other axis would require $c$ to be a rational cube. Since $c=1^3+(r^2)^3$ with $r\ne0$, this contradicts Fermat's theorem for exponent three. Thus $S=O$, and $n\equiv1\pmod3$ is necessary and sufficient.

We have classified actual maps, including integral divisibility and torsion: every section on the base change is $[1+3k]q$ for exactly one integer $k$. On the flex embedding, the residual intersection of a chord or tangent has multiplier $-m-n$ when the inputs have multipliers $m,n$. Starting from $1$, tangent gives $-2$, and successive chords with $1$ and $-2$ shift a multiplier by $3$ or $-3$. This produces the whole list. Using the marked section as origin, the tangent section differs from it by $[-3]q$, generating the infinite cyclic group. Specialization on each smooth fibre preserves the group law and the chord operation, including its tangent value when two sections coincide.

## Controls with independent sections

Dropping the condition $c=1+r^6$ exhibits two of the exceptional isogenies explicitly. The Jacobian over $\mathbf Q(z)$ has equation $y^2=x^3-432c^2(1-cz^6)^2$ via the same cubic twisting character. Applying the 3-isogeny
$$E_h\longrightarrow E_{-27h},\qquad (x,y)\longmapsto\left(\frac{x^3+4h}{x^2},\frac{y(x^3-8h)}{x^3}\right)$$
to the second quotient for $c=4$, or to the third quotient for $c=16$, and then scaling and untwisting, gives:

| $c$ | $x$ | $y$ |
|---|---|---|
| 4 | $4(1+12z^6)/z^2$ | $8(1-36z^6)/z^3$ |
| 16 | $16(3+16z^6)$ | $256z^3(9-16z^6)$ |

These are independent of the marked chord generator, by the independent differential of the originating quotient. Run `python verify.py` with SymPy to check the four quotient maps, their four differential pullbacks, the constant Weierstrass model, the two exceptional sections, and the modulo-nine exclusions.
