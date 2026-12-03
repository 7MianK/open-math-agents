# Elliptic reconstruction and geometric quotients of the arithmetic-progression sextic

Let
$$
 X_N:\ H(d,z)=(z-d)^6+z^6+(z+d)^6=Nw^6,\qquad N>0.
$$
For the positive progression one needs $0<d<z$ and $w\ne0$. In a complementary target the scaling back to the original integer equation uses the residual factor from the [earlier AP search](../r12-ap-reverse/README.md). We obtained exact inverse tests and verified planted points. A five-to-one equality remains open.

## A rational Mordell target with a complete inverse test

Write $U=d^2,V=z^2,W=w^2$. The Klein four sign quotient is the plane cubic
$$
 P(U,V)=2U^3+30U^2V+30UV^2+3V^3=NW^3.
$$
Set $u=U/W,v=V/W$ and $\delta^2=-3391$. Define
$$
 X=2(40u^2+47uv+35v^2),\qquad
 Y=-706u^3-990u^2v+690uv^2+559v^3.
$$
Then $(X,Y)$ is a point of $E'_N:Y^2=X^3-3391N^2$. The complete inverse follows from the polynomial identity
$$
 Y+P(u,v)\delta=(559+3\delta)\left(v+\frac{47+\delta}{70}u\right)^3.
$$
Indeed the constant has norm $70^3$ and the norm on the right gives $X^3$. For any rational affine point of $E'_N$, find a cube root $h=h_0+h_1\delta$ of $(Y+N\delta)/(559+3\delta)$ in the fixed quadratic field. If one exists it is unique because the field contains no nontrivial cube root of unity. Set $u=70h_1$ and $v=h_0-47h_1$. Equating imaginary and real coefficients gives $P(u,v)=N$ and the stated formula for $Y$. The norm recovers $X$. The point lifts to a positive AP if and only if $u,v$ are positive rational squares and $u<v$. Then $(d/w,z/w)=(\sqrt u,\sqrt v)$.

The map from the cubic has degree three. At $W=0$ there are three simple roots of $P$, and its Hessian is nonzero at each, giving three double poles of $X$. The cyclic three-isogeny Kummer class of the image is always that of $559+3\delta$. This class is nontrivial because 2 splits in the quadratic field, both conjugates are even, their difference has valuation one, and their product $70^3$ has valuation three. Thus their two valuations are one and two. Moreover $E'_N(\mathbf Q)[3]=0$: the roots of the 3-division polynomial have either $X=0$, giving negative $Y^2$, or $X^3=4\cdot3391N^2$, giving $Y^2=10173N^2$, a nonsquare. Since the Kummer map is a group homomorphism into an exponent-three group, every cubic lift gives an infinite-order point of $E'_N$.

For the positive interval $0<t=u/v<1$, $Y/N=G(t,1)/P(t,1)$ where $G$ is the displayed cubic for $Y$. The numerator of its derivative is $-12(40t^2+47t+35)^2$, so the real slope lies uniquely between the limiting values $-447/65$ and $559/3$. The quadratic-field inverse then gives the square test without an approximation. [Polynomial certificate](elliptic-maps.txt) [Two planted reverse tests, including denominator five](reverse.txt)

## Additional elliptic maps over fixed quartic fields

Either individual sign quotient has a twisted genus-four model
$$Nv^6=f(t)=A t^3+Bt^2+Ct+D.$$
For the quotient in the $d/z$ direction take $(A,B,C,D)=(2,30,30,3)$, $t=(d/z)^2$, $v=w/z$. The reciprocal direction has $(3,30,30,2)$ and swaps $d,z$. Choose a root $s$ of the respective quartic
$$
 s^4+20s^3+30s^2+6s-45,\qquad
 9s^4+120s^3+180s^2+24s-220 .
$$
In the fixed, $N$-independent field $\mathbf Q(s)$ put $c=B+3As$ and $b=(C-3As^2)/(2c)$. Taking the discriminant of $f(t)-A(t-s)^3$ gives precisely the quartic condition for
$$
 f(t)=A(t-s)^3+c(t+b)^2 .
$$
Therefore there is an additional map to a Mordell curve with twist coefficient linear in $N$:
$$
 X=-Ac(t-s)/v^2,\qquad Y=Ac^2(t+b)/v^3,\qquad
 Y^2=X^3+A^2c^3N .
$$
These maps have degree three on the genus-four curve, since $X$ has a double pole at each of the three simple roots of $f$ and no other poles. The numerator $t-s$ is nonzero there since $s$ has degree four. On the original sextic the degree is six.

Given a candidate quartic-field point, expand $-X/(Ac)$ in the power basis. A point from the positive rational AP on the first model necessarily has the value $(d/w)^2-s(z/w)^2$. Its quadratic and cubic coefficients must vanish and its constant and negated linear coefficients must be squares in $\mathbf Q$ with the correct strict order. Recover the positive square roots and verify the sextic equation and the chosen sign of $Y$. For the reciprocal model swap $d,z$. These checks are sufficient as well. Both maps recover the same planted nonintegral shape in [the exact verification](elliptic-maps.txt).

The differential pulled back from each elliptic curve is a nonzero constant times $(t+3b+2s)\,dt/v^5$, by differentiating the formulas and using $f=A(t-s)^3+c(t+b)^2$. The four differential lines are pairwise distinct. The minimal polynomial of $3b+2s$ has degree four in both cases, as independently checked by a resultant. They span the two-dimensional primitive order-six part of the holomorphic differentials. The remaining two differentials are $dt/v^3$ and $dt/v^4$, on the old elliptic and plane cubic quotients respectively. Thus each of these two genus-four Jacobians is geometrically isogenous to its old elliptic quotient times three curves isogenous to the $j=0$ elliptic curve.

In fact four is the minimum extension degree on which an elliptic quotient of the new two-dimensional factor can be defined. To see this let $E_0:Y^2=X^3+1$ and consider the two-dimensional $\mathbf Q(\zeta_3)$-vector space $\operatorname{Hom}(P_2,E_0)\otimes\mathbf Q$ of the new factor. All four targets are geometrically isomorphic to $E_0$. Any choice of an isomorphism gives the same projective line of homomorphisms. Distinct pullback differentials show the four lines are distinct. The quartic splitting groups are $S_4$ and their discriminants have squareclass $-3$, so the absolute Galois group over $\mathbf Q(\zeta_3)$ permutes the lines as $A_4$. Its action on the homomorphism space is linear and has finite image, since finitely many generators are defined over a number field. The projective action injects into the permutations of the four lines because fixing three projective points is the identity. After any field extension of degree at most three the image over the compositum with $\mathbf Q(\zeta_3)$ is $A_4$ or its index-three subgroup $V_4$. Neither is cyclic. A finite subgroup of $\mathrm{PGL}_2$ in characteristic zero fixing a point is cyclic, as follows by conjugating it into the affine group. So no line can be invariant. An elliptic quotient would give precisely such a line after fixing a geometric isogeny of its target to $E_0$. [Quartic-group checks](fields.txt)

## Complete list of quotients by geometric automorphisms

Write $r(d,z,w)=(d,z,\zeta_6 w)$ and $s(d,z,w)=(-d,z,w)$. The full geometric automorphism group is $\langle r\rangle\times\langle s\rangle=C_6\times C_2$.

A smooth plane curve of degree at least four in characteristic zero has all automorphisms induced by projective linear transformations (the classical uniqueness theorem for the plane model). The Hessian of the ternary defining form factors as $w^4$ times the binary octic
$$2d^8-8d^6z^2+13d^4z^4-2d^2z^6+3z^8$$
up to scalar. This octic has eight distinct geometric roots. Thus $w=0$ is the unique fourfold line of the Hessian divisor and must be preserved. A representing matrix has upper blocks $A,\mathbf b$, with coefficient $c$ on $w$ in the last row. Comparing terms linear in $w$ in the transformed equation forces the directional derivative of $H$ in direction $\mathbf b$ to vanish identically. A degree-six binary form with six distinct roots has no such nonzero direction. Hence $\mathbf b=0$.

It remains to stabilize the six distinct roots of $H(d,1)$ on the projective line. They have distinct reductions modulo 103, namely $19,21,25,78,82,84$. Any characteristic-zero projectivity permuting these roots specializes to a projectivity with the same permutation: a triple and its image determine the projectivity, and the differences within each triple are units. Examining the 120 possible ordered images of a fixed triple gives only identity and negation on all six. Their lifts to $X_N$ are exactly the displayed group.

Every nonidentity $r^k$ fixes six points at $w=0$. The elements $s$ and $r^3s$ each fix six points, on $d=0$ and $z=0$ respectively. The remaining elements with nontrivial $s$ have distinct coordinate eigenvalues and no points on the curve. Riemann–Hurwitz gives the following nontrivial quotients of positive genus:

| Geometric subgroup | Genus | Model |
|---|---:|---|
| Each of the three involutions | 4 | The two individual sign models above and $Ny^3=H(t,1)$ |
| $\langle r^2\rangle$ | 2 | $Ny^2=H(t,1)$ |
| $\langle r^3,s\rangle$ | 1 | $P(U,V)=NW^3$ |
| $\langle r^2,s\rangle$ and $\langle rs\rangle$ | 1 | The two old elliptic quotients |

The other cyclic subgroup of order six and the full group give genus zero. [Complete permutation and subgroup certificate](automorphisms.txt)

The Klein-four isotypic decomposition also identifies the whole geometric Jacobian up to isogeny. Its trivial part is the plane cubic Jacobian, isomorphic geometrically to $E_0$. Each of the three nontrivial characters contributes the complement of this factor in one of the genus-four quotient Jacobians. From the preceding calculation the two individual sign models contribute $E_{\rm old,1}\times E_0^2$ and $E_{\rm old,2}\times E_0^2$. The remaining quotient $Ny^3=H(t,1)$ has a three-dimensional Prym $P_3$ over the cubic quotient. Altogether the geometric decomposition is
$$
 \operatorname{Jac}(X_N)\ \sim\ E_{\rm old,1}\times E_{\rm old,2}\times E_0^5\times P_3.
$$
The remaining $P_3$ is geometrically simple, as can be certified by one good reduction. All these twists are geometrically isomorphic, so take $N=1$. At 7 the genus-four curve $y^3=g(t^2)$ and its elliptic quotient $y^3=g(x)$ have good reduction, with $g(x)=2x^3+30x^2+30x+3$. Their points at infinity agree in count. Thus the trace of Frobenius on the Prym over a field of $q=7^k$ elements is $-\sum_{x\ne0}\chi_2(x)\#\{y:y^3=g(x)\}$. Finite-field enumeration gives traces $3,-15,63$ for $k=1,2,3$. Newton's identities and the functional equation give the irreducible polynomial
$$
 f(t)=t^6-3t^5+12t^4-48t^3+84t^2-147t+343.
$$
The resultant $\mathrm{Res}_x(f(x),f(yx))$ has just three nonconstant irreducible factors, of degrees 1, 6, and 12, with multiplicities 6, 1 and 2. Only the linear factor $y-1$ is cyclotomic. Consequently no two distinct roots of $f$ have a root of unity as a ratio. For every $n>0$ the six conjugate $n$th powers remain distinct, so the characteristic polynomial over $\mathbf F_{7^n}$ is irreducible. No nontrivial abelian subvariety can exist even over $\overline{\mathbf F}_7$. Geometric endomorphisms of an abelian variety with good reduction specialize injectively after a finite extension, which rules out any nontrivial isogeny idempotent on the characteristic-zero Prym. [Finite-field and root-ratio certificate](prym.txt)

Consequently each rational elliptic quotient of the AP sextic belongs to one of the three rational isogeny classes provided by the two old elliptic quotients and the Klein-four cubic Jacobian. In the decomposition over the rationals, a nonzero homomorphism to an elliptic curve is nonzero on at least one factor. Neither quartic-field primitive surface has a rational elliptic quotient, and the Prym is absolutely simple. The three remaining elliptic factors are pairwise nonisogenous even geometrically: the two old factors have nonintegral $j$-invariants $221184000/3391$ and $65856000/3391$, excluding CM, whereas the cubic Jacobian has $j=0$. For the two old factors at $N=1$, both have good reduction at 11 and their Frobenius traces are $-5$ and $3$. A geometric isogeny between non-CM elliptic curves defined over the rationals would give a rank-one homomorphism lattice with Galois acting by a quadratic character. Inertia at 11 acts trivially on both Tate modules and hence on this lattice, forcing the two traces to agree up to sign. All twists have the same geometric isogeny types. [Invariants and good-reduction computations](fields.txt)

Reproduce with Python 3, SymPy and PARI/GP.

    python automorphisms.py
    python elliptic_maps.py
    gp -fq fields.gp
    gp -fq reverse.gp

    gp -fq prym.gp
