# Cube classes on the stereographic chart

Let $F>E>0$ be rational. The two numbers $F^3-E^3$ and $F^3+E^3$ represent linearly independent elements of $\mathbb Q^\times/\mathbb Q^{\times3}$. Their valuations at odd primes alone still give two linearly independent vectors over $\mathbb F_3$.

In particular, for **every** positive rational solution of $a_1^6+\cdots+a_5^6=F^6$, and for **each** index $i$, the sum of the other four sixth powers has at least two distinct odd prime valuations nonzero modulo 3. Negative valuations count for rational inputs. The same statement holds for arbitrary $F^6-E^6>0$. It implies an all-scale rejection for every quartet with sum $2^\alpha p^\beta z^3$, for $z\in\mathbb Q^\times$, arbitrary integers $\alpha,\beta$, and any one odd prime $p$. The example $2^6-1^6=3^2\cdot7$ shows that two odd primes can suffice for a difference of sixth powers.

## The sphere chart and an excluded parameter family

Write the unit four-sphere point with Cartesian coordinates $(a_1^3,\ldots,a_4^3,E^3)/F^3$. Project from its negative fifth coordinate axis pole. The four slopes and their squared norm are
$$
 t_i=\frac{a_i^3}{F^3+E^3},\qquad
 R=\sum_{i=1}^4 t_i^2=\frac{F^3-E^3}{F^3+E^3}.
$$
All ratios $t_i/t_j$ must be cubes. The individual half-difference and half-sum analysis below gives the additional condition that $R$ cannot be a cube times a rational number supported at 2 and one odd prime. This uses all five cube coordinates and the target. It adds no separate square-sum identity among the original bases.

An explicit four-parameter family already passes the cube-ratio test. For arbitrary positive rationals $u_1,\dots,u_4$ put $K=\sum_i u_i^6$ and take $t_i=K u_i^3$. Its squared norm is $K^3$. The inverse stereographic fifth coordinate $(1-K^3)/(1+K^3)$ has nonzero absolute value for $K\ne1$ and cannot have rational cube absolute value, by the theorem below; for $K=1$ the fifth coordinate vanishes. This rules out this parameter family at all scales. More generally all rational four-vectors of cube squared norm can be written $t_i=(\sum_j w_j^2)w_i$ with rational $w_i$: if $R=r^3>0$, choose $w_i=t_i/r$.

## Independent proof that the norm cannot be a cube

If $R=y^3$ with $x=E/F$, then $x^3+y^3+x^3y^3=1$. For $s=x+y$ and $t=xy$ this gives the plane cubic
$$s^3+t^3-3st=1.$$
It has exactly two affine rational points, $(1,0)$ and $(0,1)$. Here are both directions of the change to a Weierstrass model:
$$
 X=\frac{24}{1+s+t},\qquad Y=\frac{72(s-t)}{1+s+t},
 \qquad Y^2=X^3-27X^2+432X-1728;
$$
$$
 s=\frac{72-3X+Y}{6X},\qquad t=\frac{72-3X-Y}{6X}.
$$
The line $s+t=-1$ has no affine intersection with the cubic, as direct substitution shows, and $X=0$ gives $Y^2=-1728$. The only rational point of the plane cubic at infinity is $[1:-1:0]$, which maps to the identity on the Weierstrass model. The minimal model is $[1,-1,0,12,8]$ of conductor 54.

Two independent calculations give rank zero. PARI's algebraic 2-descent returns both rank bounds zero. Exact rational modular-symbol evaluation on the positive eigensymbol of the minimal model and the path from infinity to 0 gives $1/3$, hence $L(E,1)\ne0$. The analytic-rank-zero theorem of Gross–Zagier and Kolyvagin then implies algebraic rank zero. Good reduction at 5 and 7 has cardinalities 3 and 9: prime-to-characteristic injection bounds rational torsion by 3, and the displayed model has distinct points $(12,36),(12,-36)$. These and the identity exhaust its rational points. The inverse map gives the two affine points claimed. For $(s,t)=(1,0)$ the unordered pair $\{x,y\}$ equals $\{1,0\}$; for $(s,t)=(0,1)$ the quadratic for $x,y$ is $z^2+1=0$, which has no rational root.

There is also a direct deduction of the cube obstruction from classical results. Clear denominators and divide the bases by their common gcd to obtain coprime integers $f>e>0$. Let $M=f^3-e^3$, $P=f^3+e^3$. Their gcd is 1 for opposite parities and 2 when both are odd, since a common divisor divides $2f^3$ and $2e^3$. If $M/P$ is a rational cube, then both members of its reduced positive fraction are integer cubes. For gcd 1 this contradicts Fermat's theorem for exponent 3 applied to $P$. For gcd 2 it gives $f^3+e^3=2z^3$, contradicting the [three-cubes-in-progression theorem](../pythagorean-cubes/progression/README.md).

## From the ratio to two independent odd prime factors

Fermat's theorem for exponent 3 excludes cubes for $M$, $P$, and $MP=f^6-e^6$, using bases $f^2,e^2$ for the last one. The previous argument excludes $M/P$. These represent the four lines $(1,0),(0,1),(1,1),(1,-1)$ in $\mathbb F_3^2$, proving independence of the two classes.

To retain this independence after discarding 2, consider the three possible dyadic cube classes $d=1,2,4$. The Fermat cubic $r^3+s^3=d$ has no rational solution with $rs\ne0$ and $r\ne s$. Indeed
$$
 (X,Y)=\left(\frac{12d}{r+s},\frac{36d(r-s)}{r+s}\right),\qquad
 Y^2=X^3-432d^2.
$$
The inverse is $(r,s)=((36d+Y)/(6X),(36d-Y)/(6X))$. Here $d>0$ ensures $r+s\ne0$, and $X=0$ would have negative squared ordinate. The following are exact computations.

| $d$ | Algebraic rank bounds | Plus symbol on $\{\infty,0\}$ | Finite rational points $(X,Y)$ |
| ---: | :---: | ---: | :--- |
| 1 | [0, 0] | 1/3 | $(12,36),(12,-36)$ |
| 2 | [0, 0] | 1/2 | $(12,0)$ |
| 4 | [0, 0] | 1 | none |

The first row gives the two zero-coordinate solutions and the second gives $(r,s)=(1,1)$. The same nonvanishing modular-symbol argument independently proves rank zero in every row. For a separate torsion check, the orders at 5 and 7 are $(6,9),(6,12),(6,3)$ respectively. The first prime bounds the prime-to-5 torsion and the second excludes 5. On $Y^2=X^3+b$ a point of order 3 must satisfy $3X(X^3+4b)=0$ by the 3-division polynomial. For $b=-432d^2$, the candidate $X=0$ is impossible and $X^3=12^3d^2$ has no rational root for $d=2,4$. An order-two point would have $Y=0$ and $X^3=432d^2$. For $d=1,4$ the right side has 2-adic valuation 4 and 8 respectively, ruling out rational $X$ in both cases. Thus $d=4$ has no finite rational point. For $d=2$ the displayed order-two point accounts for all torsion.

If no odd prime occurred with nonzero valuation modulo 3 in $M$, then $M=d z^3$ for one of those three dyadic classes. The respective $r=f/z,s=-e/z$ contradicts the table. The same reasoning with $s=e/z$ gives an odd supporting prime for $P$. Their odd prime supports are disjoint because $\gcd(M,P)$ divides 2. Consequently the two odd-prime valuation vectors are nonzero with disjoint supports, proving the strengthened independence and the assertion about the support of $MP$. Returning to the original rational bases multiplies $M,P$ by a common cube, and $MP$ by a sixth power; all these vector statements survive.

## Four cyclotomic factors

For a primitive pair $(f,e)$ the existing cyclotomic sieve uses coefficients $(c_1,c_2,c_3,c_6)$ equal, up to sixth powers, to
$$
 f-e,\quad f+e,\quad f^2+fe+e^2,\quad f^2-fe+e^2 .
$$
The columns $c_1c_3$ and $c_2c_6$ represent the two cubic factors $M,P$ modulo cubes. The new test requires **both** columns to have nonempty odd-prime valuation support modulo 3, and their supports to be disjoint. Given only a quartet sum, the weaker test requires the union to have at least two odd primes.

In the previously computed table for the 444 primitive shapes of maximum entry 9, the quartet-sum condition alone rejects 76 shapes. Applying the column test to the 894 allocations left by the first modular sieve rejects all 894. The earlier cyclotomic quartic-squareclass refinement already excluded all these shapes, so this gives an alternative proof for that range. The test separately accepts all 1,965 coprime pairs $1\le e<f\le80$. [Classifier](classes.py) · [Recorded counts](classes.txt)

The [Lean file](Sphere.lean) proves the curve reduction, inverse coordinate formulas, rational-root classification conditional on the displayed elliptic point list, and the stereographic identity. The exact algebraic rank, modular symbol, and torsion calculations are in [PARI input](certify.gp) and [its output](checked.txt). The [standard-library Python check](local.py) independently counts the good reductions. Run the following locally from this directory.

~~~sh
gp -fq -s 128M certify.gp
python3 local.py
python3 classes.py ../cyclotomic/results.jsonl
~~~
