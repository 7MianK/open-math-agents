# The squareclass-three quartic

Let $f>e>0$. If $f^4+f^2 e^2+e^4=3h^2$, set $u=f/e$ and $v=3h/e^2$. Then $v^2=3(u^4+u^2+1)$. The rational point

$$(X,Y)=(3u^2,3uv)$$

lies on $E:Y^2=X^3+3X^2+9X$ and has $X>3$. We show this is impossible.

## A 2-isogeny descent

For a curve $y^2=x^3+Ax^2+Bx$ the standard 2-isogeny gives the other model with coefficients $A'=-2A, B'=A^2-4B$. The squareclass homomorphism $\alpha$ sends the identity to 1, the point $(0,0)$ to the class of $B$, and any other point to the class of $x$. Its squarefree representatives divide $B$. A representative $d$ in its image admits coprime integers $a,b$ satisfying

$$N^2=d a^4+A a^2b^2+(B/d)b^4.$$

The rank formula is $2^r=|\alpha(E)|\,|\alpha(E')|/4$. This is the usual 2-isogeny descent of Silverman and Tate, *Rational Points on Elliptic Curves*, Chapter III.

On $E$, we have $A=3, B=9$, and $x^2+3x+9>0$ for all real $x$. Consequently the only possible classes are 1 and 3. The identity and $(3,9)$ realize both.

The other curve is $E':y^2=x^3-6x^2-27x$. Its classes lie in $\{1,-1,3,-3\}$, and $(0,0)$ gives the class of $-27$, namely $-3$. Suppose class $-1$ occurs. We would obtain

$$N^2=-a^4-6a^2b^2+27b^4.$$

Reducing modulo 3 gives $3\mid a$, since $-1$ is not a square modulo 3. Write $a=3w$. The right side becomes

$$27(-3w^4-2w^2b^2+b^4).$$

Here $3\nmid b$. The parenthesis reduces to $b^2(w^2+b^2)\ne0$ modulo 3. Thus the right side has 3-adic valuation 3, which cannot occur in a square. This rules out $-1$. The subgroup property then rules out $3=(-1)(-3)$ as well. Both images have two elements, so the rank is zero.

## The rational points

The discriminant of the given model has only prime divisors 2 and 3. Direct enumeration gives 4 points over $\mathbb F_5$ and 8 over $\mathbb F_7$, counting the identity. Prime-to-residue-characteristic torsion injects upon good reduction. The reduction at 5 bounds all torsion of order prime to 5 by 4. The reduction at 7 rules out 5-primary torsion. The four rational points are therefore exactly

$$O,\qquad (0,0),\qquad (3,9),\qquad (3,-9).$$

In particular the assumed rational point with $X>3$ cannot exist. The finite calculations can be reproduced with [quartic-check.py](quartic-check.py).

## The squareclass-one quartic

If $f^4+f^2e^2+e^4=h^2$, take $u=f/e, v=h/e^2$. We obtain $v^2=u^4+u^2+1$. Then $(u^2,uv)$ lies on $E_1:y^2=x^3+x^2+x$ and has $x>1$.

The original descent image is $\{1\}$, since $B=1$ and $x^2+x+1>0$. The companion curve is $y^2=x(x-3)(x+1)$. The identity and its three rational points of order two realize all four possible classes $1,-3,3,-1$. The same rank formula gives rank zero.

There are eight points on each of the good reductions modulo 5 and 7. Hence the torsion order divides 8. The only rational point of order two on the original curve is $(0,0)$. For a point with $y\ne0$, the duplication formula is $x(2P)=(x^2-1)^2/(4y^2)$. A point doubling to $(0,0)$ would have $x=1$ or $x=-1$. These give $y^2=3$ and $y^2=-1$, respectively. Thus there is no rational point of order four. The complete group consists of the identity and $(0,0)$.

## A prime dividing every positive difference of sixth powers

For arbitrary positive integers $f>e$, put $g=\gcd(f,e)$, $m=f/g$, $n=e/g$, and $H=m^4+m^2n^2+n^4$. Both exclusions above apply. Consequently the squarefree part of $H$ is neither 1 nor 3. Since $m,n$ are coprime, $H$ is odd; some prime $p\ne2,3$ divides $H$ to an odd exponent. This prime divides neither $mn$ nor $m^2-n^2$, because a shared prime with the latter would divide $3n^4$. In $\mathbb F_p^\times$, the order of $m/n$ divides 6 and does not divide 2. This forces $p\equiv1\pmod3$. Finally

$$v_p(f^6-e^6)=6v_p(g)+v_p(H)\quad\hbox{is odd}.$$

Taking $e$ in turn to be each of the five bases in a proposed sextic identity gives this condition on each of its five four-term sums.
