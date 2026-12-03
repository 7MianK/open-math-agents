# Four linear contributors to a sextic identity

Suppose positive integers satisfy $F=A+B+C+D$ and $F^6=A^6+B^6+C^6+D^6+E^6$. **The four linear contributors cannot form a geometric progression, at any rational ratio or any scale.** They cannot form an arithmetic progression either. The general four-linear case stays open.

## Exact restrictions at 2, 3 and 7

Normalize by the gcd of the six bases. Unit sixth powers are 1 modulo 8, 9 and 7, respectively. At each marked prime $p$ precisely one of the five bases is a unit, and $F$ is a unit. If all were multiples of $p$, the tuple would not be primitive. If $E$ were the sole unit, the linear equality would force $p\mid F$. Thus $42\mid E$, and we can call the unique linear unit $U$ separately at each prime.

Let $s$ be the minimum of the valuations of the other four inputs (including $E$), and let $n\in\{1,2,3,4\}$ be the number with valuation exactly $s$. After dividing $F^6-U^6$ by $p^{6s}$, the residue is $n$ modulo 8, 9 or 7, respectively. Factoring the difference of sixth powers gives these exact equalities:

* At 2, $v_2(F-U)+v_2(F+U)=6s+v_2(n)$. For odd $F,U$, the factor $F^4+F^2 U^2+U^4$ is odd.
* At 3, $v_3(F-U)=6s+v_3(n)-1$. Here $F\equiv U\pmod 3$. The lifting-the-exponent formula gives $v_3(F^6-U^6)=v_3(F-U)+1$.
* At 7, $v_7(F-U)=6s$, since $F\equiv U\pmod 7$ and 6 is a unit. In particular $F>7^6$. If the smallest 7-adic valuation $r$ among the three other linear inputs is attained once, then $v_7(F-U)=r$. Hence $r=6v_7(E)$ and $r>v_7(E)$.

The condition on $E$ alone at these three primes is sharp. Given any $E\in p\mathbb Z_p$, choose $U=1, B=C=p$ and put $F=1+2p+D$. For

$$H(D)=(1+2p+D)^6-1-2p^6-D^6-E^6,$$

the trial value $D_0=-2p$ has $v_p(H(D_0))\ge6$ and $v_p(H'(D_0))=v_p(6)\le1$. Hensel's lemma gives a zero with $v_p(D-D_0)\ge6-v_p(6)$, so $D\ne0$. These are genuine primitive local solutions and allow, in particular, $E=42$ at all three primes. This distinguishes the four-linear branch from the four-quintic restriction $84\mid E$. In the earlier three-linear branch there were two omitted terms rather than one.

Four integral terms in arithmetic progression have either zero, two or four odd entries. Exactly one odd linear input is required, excluding this shape.

## Geometric progression

Write the positive rational ratio in lowest terms as $v/u$. Four integral terms have the form $k(u^3,u^2v,uv^2,v^3)$ with $k$ an integer: integrality of the last term forces $u^3$ to divide the first. The linear sum scales by $k$ and $k^6\mid E^6$, so $k\mid E$. Divide out this scale and denote the resulting omitted base by $e$. Thus $u,v$ are coprime positive integers. The congruence modulo 8 rules out both being odd. Reverse the sequence if necessary so $u$ is odd and $v$ is even. Modulo 9, if neither were a multiple of 3 then four unit sixth powers, together with $e^6$, could not equal a sixth power. Consequently exactly one of $u,v$ is divisible by 3.

Write $L=u^2+v^2$. The residual obeys

$$R=e^6=((u+v)L)^6-(u^6+v^6)(u^{12}+v^{12}).$$

Since $u^6+v^6=L(u^4-u^2v^2+v^4)$, one has $L\mid R$. Modulo $L$, substituting $v^2=-u^2$ gives

$$R/L\equiv -(3u^4)(2u^{12})=-6u^{16}\pmod L.$$

The number $L$ is coprime to $u$, is odd, and is not divisible by 3. Therefore $\gcd(L,R/L)=1$. Since $R$ is a positive sixth power, **$L=w^6$** for some positive integer $w$.

Next fix any prime $p\mid uv$ and write $r=v_p(uv)$. One of the two end bases, denoted $U$, is a unit. The other three bases have distinct valuations $r,2r,3r$. Hence $v_p(F-U)=r$. If $p>3$, division of $F^6-U^6$ by $F-U$ gives the unit $6U^5\bmod p$, so $v_p(F^6-U^6)=r$. If $p=3$, it is $r+1$ by lifting the exponent. If $p=2$ and $r\ge2$, then $F\equiv U\pmod 4$, yielding $v_2(F+U)=1$ and again $v_2(F^6-U^6)=r+1$. All these valuations are strictly below $6r$, the minimum valuation of the other three sixth powers. They therefore equal $v_p(e^6)$.

It follows that $u=D x^6, v=C y^6$ for coprime positive $x,y$, with exactly four possible coefficient allocations:

| D | C | Exclusion |
|---:|---:|---|
| 1 | 486 | $Y^2=X^3-1$ |
| 1 | 7776 | $Y^2=X^3-1$ |
| 243 | 2 | modulo 13 |
| 243 | 32 | modulo 7 |

Indeed all valuations outside 2 and 3 are multiples of six. The 3-adic valuation is 5 modulo 6. At 2 it is 5 modulo 6 or exactly 1, and the power of 2 belongs to $v$. The whole power of 3 belongs to just one parameter.

For $D=1$, the equation $w^6=x^{12}+v^2$ puts $(X,Y)=((w/x^2)^2,v/x^6)$ on $Y^2=X^3-1$ with $Y>0$. Its only affine rational point is $(1,0)$; a short proof is below. For $(D,C)=(243,2)$, reduce $w^6=D^2x^{12}+C^2y^{12}$ modulo 13. The right side is 3, 4 or 7 while a sixth power is 0, 1 or 12. For $(D,C)=(243,32)$, the right side modulo 7 is 2, 4 or 6 while a sixth power is 0 or 1. Coprimality excludes both inputs vanishing in each reduction.

## The rational points on the auxiliary curve

Translate $X=t+1$ to obtain $Y^2=t^3+3t^2+3t$. For $y^2=t^3+At^2+Bt$, the standard 2-isogeny has companion coefficients $(-2A,A^2-4B)$. The squareclass homomorphism sends $O$ to 1, $(0,0)$ to the class of $B$, and any other point to the class of $t$. Its squarefree representatives divide $B$. The rank formula is $2^r=|\alpha(E)|\,|\alpha(E')|/4$. See Silverman and Tate, *Rational Points on Elliptic Curves*, Chapter III.

The primary image is $\{1,3\}$ because $t^2+3t+3>0$ and $(0,0)$ gives the class 3. The companion has $A'=-6, B'=-3$. Its possible classes are $\pm1,\pm3$, and it realizes 1 and −3. Class −1 would require $N^2=-a^4-6a^2b^2+3b^4$ for coprime integers $a,b$. Reducing modulo 3 forces $3\mid a,N$ and $3\nmid b$. Modulo 9 the right side then equals 3 and the left side 0. Thus neither −1 nor its product with −3 occurs. Both images have order two and the rank is zero. The good reductions of $Y^2=X^3-1$ modulo 5 and 7 have orders 6 and 4. Prime-to-residue-characteristic torsion injects on reduction, bounding the rational torsion order by 2. The two rational points are $O$ and $(1,0)$. [LMFDB record](https://www.lmfdb.org/EllipticCurve/Q/144/a/3)

## Reproduction

Run `python3 verify.py` and compare with [checks.json](checks.json). The standard-library program verifies the small-field exclusions, the finite elliptic-curve counts and local quartic obstruction, and twelve Hensel controls through $p^{30}$. It also cross-checks the exact polynomial and valuation identities on coprime parameter pairs. The proof above applies without any bound on the parameters.

[Geometric.lean](Geometric.lean) independently verifies the sixth-power projection for the reduced ratio, both finite-field contradictions, and the rational map to the Mordell curve. Lean 4.33.1 accepted these four theorems with only the three standard axioms in [the audit](lean-audit.txt). The valuation classification and the Mordell rank calculation are proved in the text above.
