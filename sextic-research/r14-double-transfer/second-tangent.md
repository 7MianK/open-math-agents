# A second successive tangent never lifts to positive sixth powers

Let $K,L,c$ be positive rational numbers with $K-L=c^6$. On $KX^3+LY^3=Z^3$ start at $(1:-1:c^2)$. Take the third intersection with its tangent. At that point take the third intersection with its tangent again. The resulting point cannot have the form $(x^2:y^2:z^2)$ for nonzero rational $x,y,z$. This permits arbitrary positive rational coefficients subject only to $K-L=c^6$.

Divide $K,L$ by $c^6$ and $Z$ by $c^2$. This linear coordinate change preserves the square condition, so suppose $K-L=1$. Put $w=(K-2L)/(K+L)$. Then $-1/2<w<1$ and the first tangent gives $(w:w+1:1)$. For an affine point $(x,y)$ put $A=Kx^3$ and $B=Ly^3$, with $A+B=1$. The third tangent point has affine coordinates
$$x'=\frac{x(A+2B)}{A-B},\qquad y'=-\frac{y(2A+B)}{A-B}.$$
If $A=B$ the third point has $Z=0$. When $w>0$ the two displayed coordinates have opposite signs; $w=0$ also gives a zero coordinate. It remains to examine $-1/2<w<0$.

Set $u=w(w+1)$, so $-1/4<u<0$. Substitution into the two tangent coordinates yields
$$x'y'=\frac{u f(u)}{(2u^2-2u-1)^2},\qquad f(u)=u^4-2u^3-8u-2.$$
A projective square lift requires $u f(u)$ to be a nonzero rational square. Write $w=a/b$ in lowest terms with $b>0$, and $u=A/b^2$ with $A=a(a+b)$ coprime to $b$. The numerator of $b^8 f(u)$ is
$$A^4-2A^3b^2-8Ab^6-2b^8.$$
Its gcd with $A$ divides two. Consequently every odd prime in $A$ has even valuation. Since $u<0$ we have $u=-d r^2$, $d=1$ or $2$, with $r$ rational. The value $-d f(u)$ is then a rational square.

For $d=1$, write $u=A/B$ in lowest terms. Modulo eight the homogeneous quartic $-A^4+2A^3B+8AB^3+2B^4$ takes only residues $2,3,7$ on primitive pairs. This contradicts its being a square.

For $d=2$ the necessary curve is $y^2=-2u^4+4u^3+16u+4$. Since $u\ne0$, put $v=(y-2-4u)/u^2$. Expanding gives
$$(v^2+2)u^2+(8v-4)u+16+4v=0.$$
Hence $X=-v-1$ and $Y=[2(v^2+2)u+(8v-4)]/4$ give a finite rational point on
$$E:\quad Y^2=X(X^2+3X+9).$$

For completeness one can determine $E(\mathbf Q)$ by the elementary two-isogeny descent. The isogenous curve is $E':Y^2=X(X-9)(X+3)$. For a model $y^2=x(x^2+A x+B)$ use the standard descent homomorphism $\alpha$ equal to the squareclass of $x$, taking value $B$ at $(0,0)$ and $1$ at infinity. Its classes are represented by signed squarefree divisors of $B$. A divisor $d$ belongs to the image exactly when $H^2=dU^4+A U^2V^2+(B/d)V^4$ is soluble with coprime integers $U,V$ (including trivial representatives). The usual two-isogeny index formula is $2^{\operatorname{rank}E}=\#\alpha(E)\,\#\alpha(E')/4$.

On $E$ the quadratic factor is positive definite, $B=9$, and $(3,9)$ exists, giving precisely $\{1,3\}$. On $E'$ the point $(0,0)$ supplies $-3$. For $d=3$ the quartic is
$$H^2=3(U^2+V^2)(U^2-3V^2).$$
If $3\nmid U$, both factors are 3-adic units, since a sum of two squares with at least one unit cannot vanish modulo three. If $3\mid U$, then $3\nmid V$ and the right side divided by nine is $2\bmod3$. Both cases are impossible. Multiplication by $-3$ excludes the remaining squareclass $-1$, so $\alpha(E')=\{1,-3\}$ and $E$ has rank zero. Good reduction at $5$ and $7$ has respectively $4$ and $8$ points. The usual prime-to-residue-characteristic torsion injections bound rational torsion by $4$. Thus the entire group is infinity, $(0,0)$, and $(3,\pm9)$.

The three finite points give $u=[4Y-8v+4]/[2(v^2+2)]$ equal to $2,2,0$, respectively. None lies in $(-1/4,0)$. This excludes the second successive tangent for every allowed coefficient and scale. The method is compatible with positive first-tangent lifts, for instance $41\cdot3^6+7\cdot5^6=34\cdot4^6$.

The separate first-tangent inverse census uses $L/c^6=((2mn)^2-(m^2-n^2)^2)/(2(m^4+n^4))$ and imposes the additional restriction that $L$ itself be the sum of two rational sixth powers. The complete census for $m\le3000$ contains 1,602,823 reduced parameters. [Counts](tangent-3000.log)
