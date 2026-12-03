# A second signed marked point and its 3-adic obstruction

Let $A,B,F>0$ be rational, put $q=(A^6+B^6)/F^6$ and assume $q<1$. An entire Segre specialization seeks nonzero rational $r,s$ with

$$s^6+qr^6=1-q.$$

Indeed this equation multiplied by $F^6$ expands to five sixth powers with bases $Fs,Ar,Br,A,B$. The elliptic quotient
$$E_q:\quad y^2=x^3+q^2(1-q),\qquad (x,y)=(-qr^2,qs^3)$$
has a distinguished rational point $P=(q,q)$. This quotient uses one squared coordinate and one cubed coordinate.

**Theorem.** No finite point of $\langle P\rangle$ with nonzero coordinates satisfies both $-x/q\in\mathbf Q_3^{*2}$ and $y/q\in\mathbf Q_3^{*3}$. If the curve has rational 3-torsion, no translate $\pm P+T$ by a nonzero rational 3-torsion point gives a global solution either.

## All integer multiples of the marked point

Write $q=3^{6e}u$ where $e=\min(v_3(A/F),v_3(B/F))$. A unit sixth power equals $1\bmod 9$, so $u\equiv1$ or $2\bmod 9$ according to the number of inputs attaining this minimum.

* If $e<0$ and $r$ is integral at 3, the equation $s^6=1-q(1+r^6)$ gives the leading unit of $s^6$ equal to $-u$ or $-2u\bmod9$. Neither is 1. For $v_3(r)<0$, divide the equation by $q r^6$. The leading unit of $(s/r)^6$ is $-u\bmod9$, again impossible.
* If $e=0$ and $u\equiv2\bmod9$, an integral $r$ forces integral $s$ and the left side has residue in $\{0,1,2,3\}$, whereas $1-q\equiv8$. For a nonintegral $r$ the equations force $s/r$ to be a unit. Dividing by $r^6$ gives $1+2=0\bmod9$, impossible.
* If $e=0$ and $u\equiv1\bmod9$, the integral model reduces to $y^2=x^3$. Its smooth points over $\mathbf F_3$ are $O,(1,1),(1,-1)$. Smooth reduction is a group homomorphism and $P$ reduces to $(1,1)$. For $3\nmid n$ this gives $x(nP)/q\equiv1\bmod3$. For $3\mid n$ the point is in the formal group. A finite point in this group satisfies $x=t^{-2}(1+O(t))$ for $t=-x/y\in3\mathbf Z_3$. Thus $x/q$ is again a square. In both cases its negative is a nonsquare.
* Suppose $e>0$. Scale $x=3^{4e}X$ and $y=3^{6e}Y$. The new coefficient is $b=u^2(1-q)$, a unit square. In this model $P'=(3^{2e}u,u)$. Choose $h=u\sqrt{1-q}$ with $h/u\equiv1\bmod9$. The point $T=(0,h)$ is 3-torsion by its horizontal triple tangent. The smooth reductions of $P'$ and $T$ agree. Therefore $R=P'-T$ is a nonidentity formal point.

For $3\nmid n$, let $\epsilon=1$ or $-1$ according as $n\equiv1$ or $-1\bmod3$. Then $nP'=\epsilon T+nR$. The formal parameter $t=-X/Y$ satisfies $t(nR)/t(R)\equiv n\bmod3$. Translation has expansions
$$X(T+R)=2h\,t(R)+O(t(R)^2),\qquad X(-T+R)=-2h\,t(R)+O(t(R)^2).$$
For example, translation by $T$ is given exactly by $X(T+R)=-2hX(R)/(Y(R)+h)$. Hence both $X$ coordinates have the same valuation and $X(nP')/X(P')\equiv\epsilon n\equiv1\bmod3$. The negative of their ratio is a nonsquare.

For $3\mid n$, any finite $nP'=nR$ lies in the formal group. Write its formal parameter as $t$. The ratio $X(nR)/X(P')$ has leading unit $u^{-1}\bmod3$ and even valuation. If $u\equiv1\bmod9$, its negative is a nonsquare. If $u\equiv2\bmod9$, the second condition fails. In fact $Y(nR)=-t^{-3}(1+O(t^6))$ on this short model, so $Y(nR)$ is a 3-adic cube. But $Y(P')=u$ is a noncube. The expansions follow from $1=t^2X+b t^2/X^2$, which gives $t^2X=1+O(t^6)$ and $Y=-X/t$. The two coordinate ratios are unchanged by scaling.

For $e>0$ the original sextic always has a 3-adic point with $r=1$ because $1-2q\equiv1\bmod9$ is a sixth power. In particular, the restriction just proved is an obstruction on the cyclic subgroup, even when the source chart has local points. The script checks this positive control and gives exact sample multiples with every valuation pattern.

## The first nontrivial 3-torsion translate

Every nonzero rational 3-torsion point has $x=0$ here. Indeed the other roots of the 3-division polynomial satisfy $x^3=-4q^2(1-q)$, whence $y^2=-3q^2(1-q)<0$. Write the existing torsion point as $T=(0,q\tau)$ with $\tau^2=1-q$, allowing either sign. A chord gives
$$x(P+T)/q=-2\tau/(1+\tau),\qquad y(P+T)/q=\tau(1-3\tau)/(1+\tau).$$
If $t=r^2=2\tau/(1+\tau)$ and $y(P+T)/q=s^3$, then
$$s^3=t(1-2t)/(2-t).$$
The discriminant of $2t^2-(1+s^3)t+2s^3=0$ must be a rational square $Y^2=s^6-14s^3+1$.

For $s\ne0$, put $H=s+1/s$ and $J=Y(s+1)/s^2$. Then $J^2=(H+2)(H^3-3H-14)$. When $H\ne-2$, the pair $a=-16/(H+2), b=-16J/(H+2)^2$ gives a point with $a\ne0$ on
$$b^2=a^3+9a^2+96a+256.$$
PARI's two-descent returns rank bounds $[0,0]$ and the 2-division field has certified trivial class group. The torsion consists of $O,(0,\pm16)$. Independently, the orders of the good reductions at 5 and 7 are 3 and 12, and $(0,16)$ has order 3. Thus there is no such $a$. If $H=-2$ then $s=-1$ and $t=\pm1$; a rational square allows only $t=1$, which forces $q=0$. If $s=0$ then $t=0$ or $1/2$; neither provides a nonzero rational square. Negation proves the same assertion for $-P+T$.

For general translates the local restriction can be weaker. In the case $e>0$ above, fix the 3-adic choice of $T$ near $P'$ and take $n\equiv j\in\{1,-1\}\bmod3$. Then $nP'+jT=-\epsilon T+nR$ has $X/X(P')$ a unit of residue $-1\bmod3$, and $Y/u\equiv\pm1\bmod9$. Both local power tests hold. This last congruence follows from $X$ being divisible by $3^{2e}$ and $Y^2=X^3+h^2$ with $Y\equiv\pm h\bmod3$. These are explicit possible cosets when the global torsion exists; the genus-two argument excludes their first translates at $n=\pm1$.

## Reproduction

Run both commands in this directory. The Python verifier needs only the standard library. The PARI/GP output also includes the 2-division field's discriminant and class-group certification.

    python3 check.py
    gp -fq rank.gp

## The translates at multipliers 2, 3 and 4

The same all-parameter exclusion holds for each $\pm nP+T$ with $n=2,3,4$ and nonzero rational 3-torsion $T$. Both signs of $\tau$ are allowed. The earlier local proof excludes $v_3(q)<0$ for any source point, so $\tau^2=1-q$ makes $\tau$ integral at 3. If a division formula has a pole, then $nP+T=O$ or the formula must be evaluated before cancellation. The specific poles are addressed below.

The symbolic verifier derives the following necessary square classes for $-x(nP+T)/q$ by addition on the curve.

| $n$ | Representative |
|---|---|
| 2 | $\tau(\tau-1)(3\tau-1)$ |
| 3 | $6\tau(3\tau^2+1)(9\tau^3-9\tau^2-9\tau+1)$ |
| 4 | $8\tau(\tau+1)(3\tau+1)HJ$, where $H=27\tau^4-18\tau^2-1$ and $J=H+24\tau$ |

For $n=2$, $x_0=3\tau$ would give a rational point on $y_0^2=x_0(x_0-1)(x_0-3)$. This curve has rank zero and only its four points of order dividing 2. The possible finite values of $\tau$ are $0,1/3,1$; they contradict $0<q<1$ or $\tau\in\mathbf Z_3$.

For $n=3$, the resultant of the quadratic $3\tau^2+1$ and the remaining quartic equals $62208=2^8 3^5$. The quadratic has even degree and leading coefficient 3. At a prime outside $\{2,3\}$ dividing the denominator of $\tau$ it has even valuation. At an integral place outside this set its valuation must be even since the two factors cannot vanish together. Its positive square class therefore lies in $\{1,2,3,6\}$. Its residue is 1 modulo 3, leaving only the square class 1. The remaining quartic must itself be a square $w^2=6\tau(9\tau^3-9\tau^2-9\tau+1)$. The point $(6/\tau,6w/\tau^2)$ would lie on $y^2=x^3-54x^2-324x+1944$, whose rational group is trivial.

For $n=4$, each of $H,J$ has degree 4 and leading coefficient 27. The verifier checks that their resultants against the other factors have no prime divisors beyond 2 and 3. The same even valuation argument applies at every other prime. Both are $-1\bmod3$, leaving the signed square classes $-1$ and $2$ for each.
* If $H$ has class $-1$, set $-H=w^2$. Then $(-27\tau^2,-27\tau w)$ lies on $y^2=x^3+18x^2-27x$, whose only finite rational point is $(0,0)$.
* If $J$ has class 2, the smooth genus-one curve $w^2=2J$ has Jacobian $y^2=x^3-36x^2+432x+108864$ of rank zero and torsion order two. The two rational points $(1,8),(1,-8)$ give the entire curve, since choosing either as origin identifies it with its Jacobian. They yield $q=0$.
* The remaining combination, classes 2 for $H$ and $-1$ for $J$, forces $-\tau(\tau+1)(3\tau+1)$ to be a square. With $x_0=-3\tau$ this yields the same rank-zero curve as at $n=2$. Its points force $\tau=0,-1/3,-1$, again unavailable.

For all three identities the square multiplier is a rational function. At a zero or pole of this multiplier one must first exclude exceptional rational values. After factoring each numerator and denominator, the only rational roots of any multiplier or representative are $\tau=0,\pm1,\pm1/3$ (the symbolic checker verifies the rational root set). None of these is admissible by $0<q<1$ and 3-integrality. Thus clearing squares loses no candidate in the indicated range.

The symbolic check needs SymPy. The group and resultant computations use PARI/GP.

    python3 translated.py
    gp -fq translated.gp
