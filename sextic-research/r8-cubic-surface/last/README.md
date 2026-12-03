# A tangent-pencil obstruction at 5

Suppose $F=A+B$ and $A,B,F$ are positive rationals whose 5-adic valuations agree. Normalize by dividing each by $B$. If $r=A/B$ is 11 or 16 modulo 25, **the tangent plane at the signed-square point contains no positive rational square lift**. The two ratios are inverses modulo 25. This applies irrespective of the sizes of the bases or the denominator of the proposed lift. Among the 437 inputs it applies to 28, including the one table row left by the earlier tests: $(F,A,B)=(615313,117649,497664)$ with $A/B\equiv16\bmod25$.

Consider the normalized cubic surface with affine right side $(1+r)^6-r^6-1$, and planted point $P=(x,y,z)=((1+r)^2,-r^2,-1)$. Normalization multiplies the original cubic coordinates by a rational square and preserves square lifts. Every other affine rational point on the tangent plane of $P$ determines a rational tangent line through $P$. Its direction is
$$
 D=(-m y^3-n z^3,\;m x^2y,\;n x^2z)
$$
for a projective rational pair $[m:n]$. Indeed its dot product with the plane normal $(x^2,y^2,z^2)$ vanishes; conversely the last two coordinates of $D$ span the choices for a tangent displacement because $xyz\ne0$.

Define the homogeneous cubics
$$
 G=\sum D_i^3,\qquad J=3\sum P_i D_i^2,\qquad
 H_i=P_iG-JD_i,\quad H_4=G.
$$
The third intersection is $[H_1:H_2:H_3:H_4]$, by expanding the cubic equation along the line. Work over $\mathbb Q_5$ and scale $(m,n)$ so both entries are integral with at least one a unit. All four $H_i$ are then integral. In both classes $r=11,16\bmod25$ direct finite arithmetic shows that **one $H_i$ is a unit and another is divisible by 5 but not by 25**. This also excludes a contained line, for which $H_1=H_2=H_3=H_4=0$ would be necessary. For $G\ne0$, three nonzero square affine coordinates would require all four $H_i$ to have congruent valuation parity. The two certified entries contradict that condition. Points with $G=0$ are at infinity, and the planted point itself has two negative coordinates over the reals.

The [Python verifier](mod25.py) covers the 30 projective directions modulo 25, then checks all 600 primitive pairs modulo 25 at each ratio. It also checks that precisely 11 and 16 pass this particular parity-clash criterion among all 15 unit ratios with $r+1$ a unit. A separate [Lean theorem](RamifiedFive.lean) checks all 1,200 cases by kernel reduction. [Python output](checked.txt)

The signed singular point does lift to a point with square coordinates over $\mathbb Q_5$, since $-1$ is a square there. This explains why reducing the original two equations modulo primes did not settle this row; the parametrized branches through and away from that point carry the stronger obstruction.

~~~sh
python3 mod25.py
~~~
