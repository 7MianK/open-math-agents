# Two independent points forced by distinct sixth powers

Let $N>0$ be rational. If $x,y$ are positive and distinct and $x^6+y^6=N$, then $E_N\colon Y^2=X^3+N^3$ has rational Mordell–Weil rank at least two. The same conclusion holds for every positive rational number in the squareclass of $N$. In particular the result applies to any distinct pair among the five inputs of a proposed Euler identity.

Newton and Rouse list the following two maps to $E_N$ in §5 and show that their images are nontorsion outside the exceptional sixth-power classes in their Theorem 6. Here we establish joint independence modulo rational torsion for every distinct positive pair. We make no priority claim. [Newton and Rouse, *Integers that are sums of two rational sixth powers*](https://doi.org/10.4153/S0008439522000157)

Write $x=u/w$, $y=v/w$ with positive coprime integers $u,v$ and positive rational $w$. Set $r=u/v$, $D=u^4-u^2v^2+v^4$, and $L=u^2+v^2$. Then $LD=Nw^6$ and $\gcd(L,D)=1$. Indeed a common prime divides $3v^4$ and 3 cannot divide $u^2+v^2$. Also $D$ is odd and $D\equiv1\pmod 3$. The points and the nonzero rational two-torsion point are

$$P=(Nr^2,N^2(w/v)^3),\quad Q=(N/r^2,N^2(w/u)^3),\quad T=(-N,0).$$

## A prime of odd valuation

If $D$ were square, $(r^2,r\sqrt D/v^2)$ would lie on $E\colon Y^2=X^3-X^2+X$. The only rational points of $E$ are the point at infinity, $(0,0)$ and $(1,\pm1)$. To see this, the standard rational two-isogeny descent uses the companion with coefficients $a'=2,b'=-3$. The first squareclass group consists only of 1 since $b=1$ and $X\ge0$. The companion group has size at most four by the squarefree-divisor test for $-3$. The formula $2^{\operatorname{rank}E}=|\alpha(E)||\alpha(E')|/4$ gives rank zero. Good reductions at 5 and 7 both have eight points, so the rational torsion has order dividing 8. The point $(1,1)$ doubles to $(0,0)$, the unique nonzero rational two-torsion point. Order eight would require a point doubling to $(1,\pm1)$, whose abscissa would solve $X^4-4X^3+2X^2-4X+1=0$. Neither candidate $1,-1$ is a root. Thus $D$ square would imply $u=v$.

## Two global squareclass characters

Use the standard two-descent homomorphism $P\mapsto X(P)-e$ for a rational root $e$ of the defining cubic, with the usual derivative value at $(e,0)$ and value 1 at infinity. We use it once over the rationals and once over $K=\mathbb Q(\sqrt{-3})$. Let $\theta$ be a primitive sixth root of unity, so $\theta^2-\theta+1=0$. Put $R=P+Q$.

For $e=-N$, the rational character of both $P$ and $Q$ is $[D]$, since $X(P)+N=NL/v^2=L^2D/(w^6v^2)$ and the analogous denominator for $Q$ is $u^2$. Thus $R$ maps to 1. The special value for $T$ is $3N^2$, of squareclass 3.

For $e=N\theta$ over $K$, the character of $R$ is given by the product
$$
(X(P)-N\theta)(X(Q)-N\theta)
 =N^2(r^2-\theta)(r^{-2}-\theta)
 =-\theta\, N^2D/(u^2v^2).
$$
The factor $-\theta=\theta^4$ is a square. A positive rational number is a square in this imaginary quadratic field exactly when it is a square in the rationals: comparing coefficients in $(a+b\sqrt{-3})^2$ forces $ab=0$. Hence the character of $R$ is nontrivial. Since $[D]$ and $[3]$ are independent over the rationals, the two characters in sequence show that $P,R,T$ are independent modulo $2E_N(\mathbb Q)$. The two-torsion has dimension one, so the rank is at least two. The nontrivial first character of $T$ shows that it is not twice another point. Thus the images of $P,Q$ in the free quotient are independent modulo two. Scaling $N$ to $Ns^2$ gives the isomorphic curve via $(X,Y)\mapsto(s^2X,s^3Y)$.

More generally let several positive pairs give integers $D_i$ as above, with their sixth-power sums all in the same rational squareclass. Identify their Mordell curves by the scaling just described; it only multiplies each root difference by a square. If the $[D_i]$ span a space of dimension $h$, the common Mordell curve has rank at least $2h$. Choose a basis from the $[D_i]$. The first character on the chosen $P_i$ and $T$ gives the $h$ independent basis classes and $[3]$, whereas all $R_i$ map to 1. The second character on these $R_i$ gives the same $h$ independent classes, since positive rational squareclasses inject into the squareclasses of $K$. Thus the free rank is at least $2h$.

When $u=v$, the primitive pair is $(1,1)$, so $D=1$. The census checks this possibility separately.

## A rank-one Hasse obstruction

A concrete example is the smooth projective curve $X^6+Y^6=108578 Z^6$ with $108578=2\cdot233^2$. Its associated twist is $E_2:Y^2=X^3+8$, with rational point $(1,3)$ and certified rank one. The theorem therefore rules out two distinct nonzero absolute values. An equal pair would require $233^2$ to be a sixth power and a zero coordinate would require $108578$ to be a sixth power. Neither holds, and there is no real point at infinity. Yet there are local points everywhere. The [finite verification](local-example.txt) checks the small nonsplit primes. At $p\equiv1\pmod4$ a smooth point at infinity lifts; at good primes $p>400$ the genus-ten Weil bound is positive. The real locus is nonempty. In particular, the change from rank zero to rank at most one in the exclusion test has a concrete application.

In fact the same proof works for every prime $q$ congruent to $233$ modulo $72$ and modulo every $7\le p<400$ with $p$ prime and $p\equiv3\pmod4$, replacing $108578$ by $2q^2$. The dyadic coefficient has the same residue modulo 16 because the prime is fixed modulo 8. The resulting arithmetic progression is coprime to its modulus, so Dirichlet's theorem gives infinitely many distinct sixth-power-free coefficients. Another instance from the five-term search has $(F,A,B,C)=(15215,3010,14127,12390)$ and residual $152819165897344$ after division by $42^6$. Its squarefree part is $2387799467146$ and the same certified rank upper bound one excludes the pair. [PARI commands](rank.gp) · [Output](rank.txt)
