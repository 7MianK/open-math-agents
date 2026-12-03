# Rational secants and the signed-seed tangent plane

For the 437 previously identified everywhere-locally-soluble two-base seeds with $F=A+B\le5,000,000$, **none of the 437 signed-seed tangent planes has a positive rational square lift at any denominator**. Simultaneous local reductions of the original equations exclude 436 planes; a [modulo-25 test on the tangent-line parameters](last/README.md) excludes the last plane, $(F,A,B)=(615313,117649,497664)$. A rational square lift elsewhere on any of the 437 cubic surfaces remains possible. [Original seed table](../two-linear/five-million.json) · [Certificates](tangent-results.json)

## Surface and exact construction

Let $N=(F^6-A^6-B^6)/42^6$. The cubic surface $X^3+Y^3+Z^3=NW^3$ contains the explicit point $[F^2:-A^2:-B^2:42^2]$. A point on the affine chart $W\ne0$ with all three ratios $X/W,Y/W,Z/W$ positive rational squares would give a sextic representation. For integral arithmetic the search uses $R=42^6N$ and the isomorphic surface $X^3+Y^3+Z^3=RW^3$, with starting point $P=[F^2:-A^2:-B^2:1]$. Dividing its three affine coordinates by $42^2$ transports a point back to the $N$ model and preserves square classes.

Write $G(P,Q,T)$ for the diagonal trilinear form $P_1Q_1T_1+P_2Q_2T_2+P_3Q_3T_3-RP_4Q_4T_4$. For two points $P,Q$ their chord has third intersection
$$G(P,Q,Q)P-G(P,P,Q)Q.$$
For a direction $D$ with $G(P,P,D)=0$, the third tangent intersection is $G(D,D,D)P-3G(P,D,D)D$. These formulas follow by expanding the cubic along the line. Zero vectors and points at infinity cannot be positive lifts.

For $P=(x,y,z,1)$ the code takes integer pairs $(m,n)$ coprime, $0\le m\le H$, $|n|\le H$ and $n>0$ if $m=0$, giving the directions
$$D=(-m y^3-n z^3,\;m x^2y,\;n x^2 z,\;0).$$
Since $xyz\ne0$, these generate the full rational pencil as the parameter height grows. At fixed height the code includes the planted point, all finite tangent intersections, and all pairwise chords of these points with every relative permutation of the three coordinates. It checks the exact cubic equation each time. For a primitive integral homogeneous point with $W>0$, positive square ratios are equivalent to all four coordinates being positive integer squares: for every prime their valuations have the same parity, and at least one coordinate has valuation zero.

The finite construction used $H=9$ for the first seed and $H=3$ for every other seed. It produced 7,525 first-stage points counted up to permutation separately for each seed, 408,794 affine secant evaluations, and 44,841 all-positive evaluations across both stages. None of the all-positive evaluations had even one square affine coordinate. Chord evaluations can repeat. For $F=310385$ alone there were 38,194 affine chord evaluations and 4,660 all-positive evaluations. This bound is on tangent directions and composition depth; it imposes no explicit bound on the denominators produced.

The same code recovered both positive triples $(2,3,5)$ and $(1/5,1068/5,1)$ as third intersections from two distinct nonsquare points, checking all intermediate equations. These give integral residuals 16418 and 94974603718970, respectively. The controls exercise the construction and its square test independently of the signed-seed hypothesis. [Construction](construct.py) · [Output](construction.json)

## An all-denominator obstruction on the tangent plane

In the $N$ model a square lift on the tangent plane at the signed seed has to satisfy, in primitive integer coordinates $x,y,z,w$ with $w\ne0$,
$$
 x^6+y^6+z^6=Nw^6,\qquad
 F^4x^2+A^4y^2+B^4z^2=42^4Nw^2 .
$$
The finite tests below use both equations simultaneously.

**At 2, 3 and 7.** Let $x/w,y/w,z/w$ be the rational bases and let $k$ be the smallest of their $p$-adic valuations. After division by $p^k$, each normalized unit sixth power contributes 1 modulo $8,9,7$, respectively, and a nonunit contributes 0. There are between one and three units, so the valuation of the normalized sixth-power sum is 0 or 1. It follows that $k=\lfloor v_p(N)/6\rfloor\ge0$. Set $N_0=N/p^{6k}$.

For these seeds $F$ and exactly one of $A,B$ are $p$-adic units. The quadratic equation after division by $p^{2k}$ has right side $42^4p^{4k}N_0$. At $p=3,7$, reduction modulo $p$ forces both base coordinates with unit coefficients to be nonunits, since $-1$ is a nonsquare and the coefficients are fourth powers. For $p=2$, use reduction modulo 4 and the fact that a sum of two squares is 0 modulo 4 only when both are even. The remaining normalized base must be a unit. Thus $N_0$ must be 1 modulo $8,9,7$, respectively. These tests exclude 418 tangent planes.

**Other projective reductions.** At an ordinary test prime, reduce both displayed equations modulo $p$. If $w$ is a unit, normalize it to 1; otherwise normalize another nonzero coordinate to 1. All residue squares including zero are considered. At least one coordinate is nonzero by primitivity. Twelve more tangent planes have no such point. The first checker enumerates the projective charts; the independent checker eliminates one squared coordinate using the linear equation in $x^2,y^2,z^2$.

**Primes dividing the residual.** Suppose $p>7$ and $e=v_p(N)>0$ is not divisible by 6. For any putative rational solution choose the minimum valuation $k$ of its three affine bases. From the sextic equation, $6k\le e$. Dividing that equation by $p^{6k}$ and the quadratic equation by $p^{2k}$ leaves both right sides divisible by $p$: $e-6k$ is positive and $e-2k>0$. Thus the three reduced squares define a nonzero projective point over $\mathbb F_p$ on the Fermat plane cubic and on the tangent at $P=[F^2:-A^2:-B^2]$. This planted point lies on the reduced Fermat cubic because $p\mid N$.

The line meets the cubic at $P$ twice and its third intersection $Q$, possibly $P$ again. One checker expands the cubic on a basis of the tangent line. A separate checker uses
$$Q_i=P_i(P_{i+1}^3-P_{i+2}^3),$$
with cyclic indices. Both confirm the computed points and tangent membership. If each of $P,Q$ has two nonzero coordinates of different quadratic character, neither can be represented by three squares up to a common scale. Six additional tangent planes are excluded this way. The two calculations agree on these 436 exclusions. The [tangent-pencil calculation](last/README.md) closes the final row. [First verifier](tangent_obstruction.py) · [Independent verification](verify.py)

There is a direct corollary for any primitive split $F=A+B$ with integral $N$. If some $p>7$, $p\equiv3\bmod4$, divides $A$ with $6\nmid v_p(A)$, the tangent plane has no rational square lift. Indeed $p\nmid B$, and expansion of $(A+B)^6-A^6-B^6$ gives $v_p(N)=v_p(A)$, since its term $6AB^5$ has strictly lowest valuation. Modulo $p$ the tangent at $[B^2:0:-B^2]$ is $X+Z=0$, which forces $Y=0$ on the Fermat cubic. The only intersection $[1:0:-1]$ cannot be projectively square. The same conclusion holds after exchanging $A$ and $B$. This height-independent corollary alone applies to 241 of the 437 seeds.

Reproduce from this directory with Python 3. The secant program regenerates the indicated output file.

~~~sh
python3 tangent_obstruction.py > /tmp/ternary-tangent-check.json
cmp /tmp/ternary-tangent-check.json tangent-results.json
python3 verify.py
python3 last/mod25.py
python3 construct.py --out /tmp/ternary-secants-check.json
cmp /tmp/ternary-secants-check.json construction.json
~~~
