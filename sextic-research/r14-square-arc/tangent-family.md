# Positive local branches and the genus of the tangent quotients

A different split point gives direct tangents with strictly positive real square coordinates. Normalize the right-hand base to 1. Write the other five bases as
$$
 A,\quad rT,\quad T^3 U,\quad dT^3,\quad T .
$$
The first two are the two negative coordinates in the signed seed. Here $0<r<1$, $d\ne0$. A boundary seed with positive leading coefficients has $d^2+U_0^2=1-r^4$, with $d,U_0>0$ rational. The original equation and tangent plane become
$$
A^6+(r^6+1)T^6+(U^6+d^6)T^{18}=1,\qquad
U^2+d^2 A^4+r^4=1+(U^6+d^6)T^{12}.
$$
At $(T,A,U)=(0,1,U_0)$ the Jacobian determinant with respect to $(A,U)$ is $12U_0$. Thus this is a rational formal branch, with real positive lifts for sufficiently small positive $T$ and analytic lifts over every $\mathbf Q_p$ near zero. One example is $r=1/3,d=8/9,U_0=4/9$. In integral-scaled notation $T=3t$, its physical bases are $A,t,t^3 U',24t^3,3t$ with $U'(0)=12$. Here $A=1-365t^6/3+O(t^{12})$ and $U'=12+11680t^6+O(t^{12})$. Another is $r=2/3,d=1/9,U_0=8/9$.

## The common trigonal model

Put $m=1-r^{-2}+r^{-4}$, $k=r^4(1+r^2)/d^2$, $x=A^2$, $z=U^2/d^2$. Elimination gives the bidegree $(6,3)$ curve
$$
(z+x^2+k-mk)(z+x^2+k)^2=(z^3+1)(1-x^3)^2.
$$
The reverse formula is $T^6=(1-x^3)/(d^2(z+x^2+k))$. Positive square $x,z$ and a positive rational sixth power for this expression recover all five bases. The denominator is positive in the target region.

Every physically relevant specialization is geometrically irreducible. Over the geometric $x$-line, write $u=1/x$ and homogenize the cubic by multiplying by $u^6$. At $u=0$ the only point is $z=0$; the terms on the first Newton edge are $-z^3+k(3-m)u^2$. Here $m>1$ and $m=3$ would force $r^{-2}=2$, which excludes rational $r$. The edge has coprime lengths 3 and 2. The cubic is therefore irreducible over $\overline{\mathbf Q}((u))$ and totally ramified at infinity.

There are three ordinary nodes at $x^3=1$, with $z=-x^2-k$. Indeed $mk\ne0$ and $(x^2+k)^3\ne1$ for rational $k>0$, so the two branches have distinct geometric tangents. The cusp at infinity has delta invariant one. The arithmetic genus of a bidegree $(6,3)$ curve is ten, hence the geometric genus is at most six.

Write $D(x)$ for the discriminant in $z$ divided by $(1-x^3)^2$ and by its constant content. Its degree is 14, with leading coefficient a nonzero constant times $k^2(m-3)^2$. The discriminant in $x$ of $D$ factors into monomials in $k,m,m-3,4m-3$ and three irreducible mixed factors. Their degrees in $k$ and multiplicities are $(3,1),(15,3),(18,1)$. The degree-three factor is $(4m-3)k^3-4m+12$. In characteristic zero the rational roots in $m$ of the three factors' own $k$-discriminants or pairwise $k$-resultants form exactly the set $0,3/4,1,3/2,3$. None occurs. For $m=3/2$, the equation for $r^{-2}$ would have discriminant 3. For all other relevant $m$, the roots are simple within each factor and distinct between factors. [Exact elimination](tangent_parameters.py) · [Verification](tangent_parameters.txt)

As a polynomial in the varying parameter $k$, the discriminant of $D$ thus vanishes to order at most three at each nonzero $k$. The resultant is a determinant of a polynomial matrix, whose order of vanishing dominates the corank at specialization. The corank of the Sylvester matrix of $D,D'$ equals their gcd degree. Thus at most three of the fourteen roots are repeated when counted as degree lost to the gcd, and at least eight roots are simple. These give at least eight geometric ramification contributions: the cubic discriminant has odd valuation at every such root, including any lying over $x^3=1$, since the removed factor is square. The totally ramified point at infinity contributes two more. Riemann–Hurwitz for the degree-three map gives genus at least three. Consequently **no rational coefficient specialization in this positive family gives genus one or two**.

The universal lower bound improves to **five**. On either multiplicity-one component the Sylvester corank bound gives $\deg\gcd(D,D')\le1$ directly. For the multiplicity-three component, form the degree-14 Bézout matrix of $D,D'$ in the power basis, and take its leading $13\times13$ principal minor. Its degrees in $k,m$ are 119 and 71. Strip a monomial in nonzero $k$ and the content in $m$; the only rational content roots are $0,3/4,3$. The minor and the multiplicity-three equation are then polynomials of degrees 23 and 5 in $k^3$. Their resultant has degree 452 in $m$ and its only rational roots are $0,3/4,3$. This proves rank at least 13 on the multiplicity-three component at every admissible rational specialization. The Bézout matrix corank equals the gcd degree. At least twelve of the fourteen residual roots are therefore simple, giving at least fourteen ramification contributions including infinity. Consequently **the only possible genera are 5 and 6** for every positive rational $r,d$ under consideration. [Bézout minor calculation](tangent_minor.py) · [Output](tangent_minor.txt)

## Every positive rational specialization has genus six

The divisor of repeated roots of $D(x)$ has degree at most one by the verified Bézout bound. Thus any singularity other than the three known nodes and the cusp has rational coordinates. In detail, an affine singularity away from $x^3=1$ gives a multiple zero of the cubic discriminant. Locally at a double root this follows by factoring off the simple factor and completing the square; the local quadratic has zero constant and linear derivative in $x$ at the singular point. At a triple root the cubic discriminant has no linear terms at all. The repeated residual root must consequently be rational. The multiple root $z$ over this rational $x$ is likewise rational since its defining polynomial has degree at most three. The cubic leading coefficient is $x^3(2-x^3)$. A point at $z=\infty$ with $x^3=2$ is smooth because this coefficient has a simple zero. For $x=0,z=\infty$ the coefficient of $1/z$ in the projective chart is $k(3-m)\ne0$.

At $x=0$, the residual discriminant is proportional to $k^3(m-3)^2((4m-3)k^3-4m+12)$. If this were zero then
$$
d^6=\frac{r^{12}(1+r^2)^2(2-r^2)^2}{4(1-2r^2)}.
$$
Hence $s=\sqrt{1-2r^2}$ is rational with $0<s<1$, and $\lambda=2d/r^2$ has $\lambda^3=(9-s^4)/s$. The rational point $(\lambda/s,3/s^2)$ on $Y^2=X^3+1$ would have $Y>3$. To see why this is impossible, translate the rational 2-torsion point to zero to obtain $v^2=u(u^2-3u+3)$; its dual 2-isogeny gives $v^2=u(u^2+6u-3)$. The first square-class image is $\{1,3\}$ because $u$ is nonnegative, the squarefree classes divide 3, and the rational 2-torsion gives the class 3. The dual image contains $1,-3$; the class $-1$ would require $-a^4+6a^2b^2+3b^4$ square for coprime integers $a,b$, which is impossible modulo 9. Closure under $-3$ then excludes the class 3 as well. The 2-isogeny rank formula gives rank zero. Reduction at the good prime 5 bounds the rational torsion by six and all six rational points are supplied by infinity and the affine points $(-1,0),(0,\pm1),(2,\pm3)$.

At $xh\ne0$, put $h=1-x^3, b=z^3+1, v=z+x^2+k$ and let $f=(v-mk)v^2-bh^2$. At an affine singularity the combination $(f_x-2x f_z)/(6xh)$ would give
$$
z^2h+x(z^3+1)=(xz+1)(x+z^2-x^2z)=0.
$$
For $xz=-1$, $p=v/h$ satisfies $p^3-3pz^2+2b/h=0$ by eliminating $mk$ from $f=f_z=0$. This becomes $(xp-2)(xp+1)^2=0$. The root $xp=-1$ would imply $k=0$. For $xp=2$, one has $k=3h/x$ and $mk=v-bh^2/v^2=9h/(4x)$, contradicting $m>1$.

For the other factor put $u=xz$. Since $x\ne0$, also $z\ne0$. Now $u^2=x^3(u-1)$, and $(-4/x,4(2/u-1))$ is a rational point on $Y^2=X^3+16$ with $X\ne0$. Any such point maps under the rational 3-isogeny
$$
(X,Y)\longmapsto\left((X^3+64)/X^2,\ Y(X^3-128)/X^3\right)=(a,b)
$$
to $b^2=a^3-432$. Here $a\ne0$, and the rationals $(36+b)/(6a)$ and $(36-b)/(6a)$ have cubes adding to 1. Fermat's last theorem for exponent three forces one to be zero, so $a=12$. Its preimage requires $X^3-12X^2+64=0$. The rational-root test excludes every candidate. Thus the second critical factor is also impossible.

There are no remaining geometric singularities. Subtracting the three node contributions and one cusp contribution from arithmetic genus ten gives **geometric genus exactly six for every $0<r<1$ and every $d>0$ rational**. The boundary condition $d^2+U_0^2=1-r^4$ is optional for this genus statement. [Symbolic identities and small-curve checks](tangent_singularities.py) · [Verification](tangent_singularities.txt)

## Numerical checks

For each of the two displayed boundary seeds the residual discriminant is squarefree of degree fourteen. The fourteen simple branch points and total ramification at infinity give genus six. Across all 773 reduced ratios $0<r<1$ of height at most 50, all possible rational $k$ giving a repeated residual branch point were determined by exact rational factorization of the three mixed factors. None passes the strict real boundary condition $0<r^4(1+r^2)/k<1-r^4$. This proves genus six for every positive rational boundary seed in this height range, with no bound on the other parameters. [Examples and coefficient search](tangent_examples.py) · [Output](tangent_examples.txt)

For $r=2/3,d=1/9$, a separate test looked directly for original five-term witnesses with $0<A<1$ and denominator at most 10,000. Using $T=3t$ gives a cubic in $y=(27 U)^2$
$$
(y+9x^2-585)(y+9x^2+208)^2=(y^3+729)(1-x^3)^2.
$$
Here $t^6=(1-x^3)/(y+9x^2+208)$. For each rational prime up to 239, the test retains possible square $y$, nonintegral $y$ if the leading coefficient vanishes, either integral or nonintegral $t$ if the denominator vanishes, and all poles of $A$. Forty-seven restrictive primes remove all reduced $0<A<1$ in the stated range. The positive local branches established above allow arbitrary small $T$ at any prescribed finite collection of places. No global positive rational lift was found. [Point search](tangent_points.py) · [Output](tangent_points.txt)
