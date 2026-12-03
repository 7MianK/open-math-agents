# Elliptic quotients and an inverse for AP row 45

A second square-class descent proves the row-45 curve has no rational point. The elliptic-quotient calculations below supply intermediate arithmetic information. [Terminal obstruction and verifier](obstruction/README.md)

Let $N=16829761372931924273=740945129\cdot22713910537$,
$f(T)=T^3+30T^2+60T+12$, $K=\mathbf Q(\theta)$ for $f(\theta)=0$,
and $D=10173=3\cdot3391$. The splitting field is $S=K(\sqrt D)$, a totally real $S_3$ extension, since $f$ is irreducible and its discriminant is $144D$. Put
$$
 \gamma=11551489899071508\theta^2+343943789306256911\theta+615647778528778658,
 \qquad c=\gamma/f'(\theta).
$$
We have $\operatorname{Nm}\gamma=4N$, $\operatorname{Nm}c=-4N/(144D)$.
The [previous genus-109 covering](../r13-ap-cubic/torsor/README.md) sends each of its rational points to the smooth plane sextic
$$
 W_c:\quad \operatorname{Tr}_{K/\mathbf Q}(c\beta^6)=0,\qquad [\beta]\in\mathbf P(K).
$$
Indeed the covering equation is $\gamma t^2\beta^6=(2d^2-\theta z^2)\operatorname{Nm}(\beta)^2$ and $\operatorname{Tr}(a/f'(\theta))$ extracts the quadratic coefficient. In particular $W_c$ has points over every completion for this row. Its genus is ten since it is geometrically diagonal of degree six. It is a different intermediate curve from the ternary cubic $T_\gamma$ reached by replacing $\beta$ by $\beta^2$.

## Two new elliptic quotients over number fields

Subscripts denote embeddings into $S$. Write $s_i=c_i\beta_i^6$, so their sum is zero and all $\beta_i$ are nonzero at rational points. For distinct $i,j,k$, put
$$
 H=\frac{\beta_j\beta_k}{\beta_i^2},\quad U=\frac{s_j-s_k}{\beta_i^6},
 \quad U^2=c_i^2-4c_jc_kH^6.
$$
The transposition interchanging $j,k$ negates both $U$ and $\sqrt D$. Thus
$$
 X=Dc_i^2/H^2,\qquad Y=D\sqrt D c_i^2 U/H^3
$$
belong to the copy $K_i$ of the cubic field. They give a point on
$$
 E_{114}:Y^2=X^3-4D^3\operatorname{Nm}(c)c_i^3=X^3+3391^2Nc_i^3.
$$
In intrinsic cubic-field arithmetic let $n=\operatorname{Nm}\beta$ and $c\beta^6=a\theta^2+b\theta+d_0$. The coordinates, up to the sign of $Y$, are $X=Dc^2\beta^6/n^2$ and
$$
 Y=12D^2c^2[b-a(30+\theta)]\beta^3/(f'(\theta)n^3).
$$
This uses $(\theta_j-\theta_k)f'(\theta_i)=\pm12\sqrt D$.
Two degree-one good reductions, at $\theta=2$ over 5 and 13, have orders 6 and 7. The 5- and 13-primary torsion are each excluded by the other place and every remaining prime by the gcd. Hence $E_{114}(K)$ is torsion-free.

An ordered triple gives a second kind of map over $S$:
$$
 X=-c_ic_j\beta_j^2/\beta_k^2,\quad Y=c_i^2c_j\beta_i^3/\beta_k^3,\qquad
 E_{123}:Y^2=X^3-c_i^3c_j^2c_k .
$$
The equation follows directly by multiplying $s_i+s_j+s_k=0$ by a monomial. At the six degree-one places over 43 the group orders are $52,36,39,57,39,31$ with gcd 1; over 47 all six orders are 48. This excludes all torsion over $S$. A solution therefore requires positive rank of both new number-field elliptic curves. [Cubic-field reductions](torsion.txt) · [Splitting-field reductions](sextic-field.txt)

## Exact reconstruction from an elliptic point

For an affine $K$-point on $E_{114}$ with $X\ne0$, the following conditions characterize the image in the $X$-coordinate of $W_c(\mathbf Q)$.

1. $\operatorname{Tr}(X/c)=0$, and $X/(Dc^2)=r^2$ with $r\in K$ of norm one (either square root may be tested).
2. For the three embeddings of $r$, both $r_2/r_1$ and $r_3/r_1$ are cubes in $S$.

Necessity uses $r=\beta^3/n$. For sufficiency take the unique real cube roots $u_i=(r_i/r_1)^{1/3}$ in $S$, including $u_1=1$. Their projective triple is Galois invariant for the usual action permuting the indices, since all its pair ratios are the unique real cube roots. It thus gives a $\mathbf Q$-point in the split-coordinate description of $\mathbf P(K)$. Explicitly, divide every $u_i$ by the same nonzero $\sum_j\theta_j^e u_j$ for some $e=0,1,2$; such a denominator exists by the Vandermonde determinant. The three results are conjugates of an element $\beta\in K$. The ratios plus $\operatorname{Nm}r=1$ give $\beta_i^3/n=r_i$ by uniqueness of the real cube root of one. The trace condition is then the defining equation of $W_c$, and the map reconstructs the given $X$. The two possible ordinates differ by sign.

For the final AP check expand $\gamma\beta^6=m-\theta b$, which is linear by the trace equation. The genus-109 lift with positive progression is equivalent to $m/2$ and $b$ being positive rational squares and $m/2<b$. The positive square roots divided by $|n|$ give $d/t,z/t$. Evaluating the original sixth-power equation verifies the recovered progression. Both quotient formulas and both cube roots are checked on the planted progression $(z-d,z,z+d)=(1,2,3)$, in two different twists related by a nonscalar sixth power. [Planted reconstructions](splitting.txt) · [Intrinsic formulas](formulas.txt)

## The Jacobian and a rank-twenty necessary condition

Write $L=S(\zeta_{12},\sqrt[3]2)$,
$M=L(\sqrt[6]{c_1},\sqrt[6]{c_2},\sqrt[6]{c_3})$.
At the three primes of $K$ over $p=740945129$, the valuations of $c$ are $(1,0,0)$. The prime is completely split in $S$ and $L/S$ is unramified there. Choosing three places permuted over these produces the identity valuation matrix for the $c_i$. Hence their Kummer classes freely generate $(\mathbf Z/6)^3$, and $G=\operatorname{Gal}(M/L)=(\mu_6)^3$ scales $Z_i=\sqrt[6]{c_i}\,\beta_i$ independently.

Over $M$, the curve becomes $\sum Z_i^6=0$. Its elliptic quotients lie in three permutation orbits. They are the cubic quotient on the squares $Z_i^2$; the three symmetric quotients with distinguished $i$; and the six ordered quotients. On the uniform Fermat sextic their targets can all be identified over $L$ with $E_*:y^2=x^3+1$. Indeed for the symmetric and ordered models the constant terms can be taken as $-4,-1$, and a standard Jacobian model of the Fermat cubic is isomorphic to $y^2=x^3-432$. The needed sixth roots lie in $L$.

Use the endomorphism convention $[\lambda]:(X,Y)\mapsto(\lambda^2 X,\lambda^3 Y)$, $\lambda\in\mu_6$. The symmetric images have exponent triples $(2,5,5)$ at $(i,j,k)$ and the ordered ones $(3,4,5)$, by substituting the $Z_i$ in the two coordinate formulas. On the cubic, after picking a flex for origin, the action on the elliptic group includes translation by a flex difference, hence by a 3-torsion point. Modulo torsion the character is $(4,4,4)$: with Fermat cubic coordinates $u,v$ proportional to $Z_1^2/Z_3^2,Z_2^2/Z_3^2$, its differential $du/v^2$ scales by $\prod_i\zeta_i^2$ and $[\lambda]^*(dX/Y)=\lambda^{-1}dX/Y$. The ten different characters label ten linearly independent quotient differentials, hence the full ten-dimensional space.

In particular over $\mathbf Q$ there is an isogeny
$$
 \operatorname{Jac}(W_c)\sim
 \operatorname{Jac}(T_\gamma)\times
 \operatorname{Res}_{K/\mathbf Q} E_{114}\times
 \operatorname{Res}_{S/\mathbf Q} E_{123}.
$$
The homomorphisms are defined by the curves' maps on degree-zero divisors. After base change they give exactly the ten independent lines above. Each restriction-of-scalars factor is simple **over $\mathbf Q$**. In the geometric CM homomorphism space into $E_*$, any rational isogeny subfactor gives a Galois-stable subspace. The diagonal Kummer subgroup acts with multiplicity-one characters, so such a subspace is a sum of character lines. The Galois group over $\mathbf Q(\zeta_3)$ permutes each indicated set transitively since $S$ is totally real and its group is $S_3$. This leaves only the whole orbit or the empty set. In particular the only rational elliptic factor up to isogeny is the previously studied cubic Jacobian.

Any $W_c(\mathbf Q)$-point gives ten nontorsion images over $M$. For the nine new images this follows from torsion-free descent fields. For the cubic image use the degree-three map $T_\gamma\to C: \operatorname{Nm}(M_0-\theta B)=4NV^3$, followed by the [Hessian map to the rational Mordell curve](../r13-ap-geometry/README.md). The composite sends every geometric flex of $T_\gamma$ to infinity: a coordinate of the diagonal cubic vanishes there, hence $V=0$, and the Hessian map has a pole there. Its linear part is an isogeny. On $C(\mathbf Q)$ the Hessian map has fixed nontrivial cubic Kummer class $559+3\sqrt{-3391}$ and the target has no rational 3-torsion. Thus its image is nontorsion at every rational point, as is the originating point of the geometric cubic with a flex origin.

Consequently in $E_*(M)\otimes\mathbf Q$ we have ten nonzero eigenvectors with ten distinct characters of $G$, linearly independent over $\mathbf Q(\zeta_3)$ since that CM acts over $M$. All ten characters are nontrivial and the points fixed by $G$ contain $E_*(L)$. A positive solution forces
$$
             \operatorname{rank}_{\mathbf Z} E_*(M)-\operatorname{rank}_{\mathbf Z} E_*(L)\ge20 .
$$
The baseline itself has rank at least two: $(\sqrt[3]2,\sqrt3)$ on $E_*(L)$ untwists using $\alpha=\sqrt3\sqrt[3]2$ to $(6,18)$ on $y^2=x^3+108$. Its fourth multiple has $x=33/4$, so Lutz–Nagell proves infinite order; CM gives the second rank direction. The absolute lower bound is therefore at least 22.

Already over the degree-48 field $S_2=S(\sqrt{c_1},\sqrt{c_2},\sqrt{c_3})$, the smaller Mordell curve $Y^2=X^3+3391^2 N$ must gain at least three in rank over $S$. Untwist the three symmetric points by $(X_i/c_i,Y_i/c_i^{3/2})$. The independent sign changes in $\operatorname{Gal}(S_2/S)=(\mathbf Z/2)^3$ distinguish three nonzero eigendirections.

This lower bound is conditional on existence of the solution. An unconditional upper bound below 20, or vanishing of either new Mordell rank, has yet to be established.

A direct exhaustive computation on $W_c$ excludes all power-basis representatives of primitive height at most 9,176,578,803. [Computation and exact scope](HEIGHT.md)

## Arithmetic of the new cubic-field target

The conductor norm of $E_{114}/K$ is $2^8 3^2 3391^4 N^6$. The Tamagawa product is 108 and the product on the dual 3-isogenous curve is 36. The differential adjustment for the short-model isogeny with leading coefficient 1 is a factor of 3 at the unique prime over 3. At the other finite places the differential is a unit. The real factors multiply to $1/9$ since two embeddings have positive Mordell coefficient. The global isogeny Selmer ratio is therefore $(36/108)\cdot 3/9=1/9$. Each rational isogeny kernel is trivial because the coefficient has mixed signs. Thus the complementary isogeny Selmer group has dimension at least two. This computation alone gives no rank-zero certificate. [Local data](parity.txt)

The two 3-isogeny kernel fields over $K$ have absolute discriminants $-2^8 3^7 3391^3N^2$ and $2^8 3^6 3391^3N^2$. The check computes the discriminant both relatively and absolutely using the integral equivalent radicands $N\gamma f'(\theta)$ and $-3N\gamma f'(\theta)$. [Discriminants](fields.txt)

For the existing rational Jacobian, Fisher–Newton give the full 3-Selmer Cassels–Tate pairing, and van Beek–Fisher give an isogeny Selmer pairing. The alternating pairing on the previously found one-dimensional isogeny Selmer space gives no such rank bound. No runnable Sage/PARI implementation of the full pairing was identified in this check. [Fisher–Newton](https://arxiv.org/abs/1306.1410) · [van Beek–Fisher](https://arxiv.org/abs/1711.02432)

Recompute locally using Python 3 with SymPy and PARI/GP 2.17.

    python torsion.py
    python sextic_field.py
    gp -fq formulas.gp
    gp -fq splitting.gp
    gp -fq parity.gp
    gp -fq fields.gp
