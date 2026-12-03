# A locally soluble sextic with a rational cyclic quotient point and no rational lift

Let $M=19\cdot6121=116299$ and $N=2M^2=27050914802$. The smooth plane sextic
$$
C_N:\quad x+y+z=0,\qquad x^6+y^6+z^6=Nw^6
$$
has points over every completion of the rational field and no rational point. Its genus-four quotient by cyclic permutation of $x,y,z$ has an affine rational point.

## A rational quotient point

The polynomial $T^3-116299T-3488970$ is irreducible modulo 7 and has discriminant $77222536^2$. Its roots $\theta_1,\theta_2,\theta_3$ generate a cyclic cubic number field. For a root of $T^3-uT-v$, Newton's identities give trace zero and sixth-power trace $2u^3+3v^2$. Substituting $u=M$, $v=30M$ gives $2u^3+3v^2=7^6N$. Use $x_i=\theta_i/7$ and $w=1$. The oriented orbit of the three conjugates is rational on the quotient.

The cyclic group acts freely. At a finite fixed point all three coordinates would be equal. At infinity a projective eigenvector of a three-cycle with trace zero is proportional to $(1,\zeta,\zeta^2)$ or its conjugate, and its sixth-power sum is 3. Thus Riemann–Hurwitz gives quotient genus four from the plane sextic's genus ten.

## Points over all completions

Write $H(t)=t^6+(1+t)^6+1$. Its discriminant is $-2^6 3^7 11^3$. A real point with three nonzero sixth-power bases comes from $(x,y,z)=(1,1,-2)$. At 2 and 3 use $t=0$, since $H(0)/N=1/M^2$ is a unit sixth power at each prime (residues 1 modulo 8 and 9). At 19 and 6121, $H$ has simple roots 3 and 59 respectively. They give local points with $w=0$, and Hensel's lemma applied to $H(t)=Nw^6$ with $w$ sufficiently small gives nonzero $w$ as well. At each remaining prime $5\le p\le400$, the verifier finds a residue pair satisfying $H(t)=Nw^6$ and $w\ne0$. The $w$ derivative is a unit. At every other prime the plane curve has good reduction and the Hasse–Weil bound $p+1-20\sqrt p>0$ supplies a point that lifts by smoothness. All local points can be perturbed away from zero coordinates.

## Incompatible reductions of a rank-one elliptic point

If $x+y=0$ at a rational point then $2x^6=Nw^6$, requiring $M$ to be a rational cube. At other points write $s=(x-y)/(x+y)$ and $W=w/(x+y)$. Expansion gives
$$
s^6+15s^4+15s^2+33=64M^2 W^6.
$$
The point $Q=(s^2,8MW^3)$ lies on $E:Y^2=X^3+15X^2+15X+33$. The displayed PARI rank bounds are $[1,1]$ and the rational torsion group is trivial. Write $E(\mathbf Q)=\mathbf ZG$ and $P=(1,8)=kG$. The order of $P$ modulo 19 is 4. The order of the full group is 24 and it has full two-torsion, so its exponent is not divisible by 8. Hence $k$ is odd. In particular multiplication by $k$ preserves the 2-part of the reduction order of $G$ at each good prime. The orders of $P$ modulo 19 and 6121 are 4 and 1014. Their 2-parts are 4 and 2.

Both primes divide $M$ exactly once. A pole of $s$ at either prime would give left-side valuation $6v(s)$ and right-side valuation $2+6v(W)$, which disagree modulo 6. Thus $s$ and then $W$ are integral there. The point $Q$ reduces to a finite point with $Y=0$, of order exactly 2. Writing $Q=nG$, the order at 19 forces $v_2(n)=1$ and that at 6121 forces $v_2(n)=0$. This contradiction proves $C_N(\mathbf Q)$ empty.

## The general lifting criterion

For any positive rational $N$, the real projective sextic has no point at infinity. Every real point of its cyclic quotient lifts over the reals because a torsor of order three has trivial cohomology over the reals. Thus rational quotient points, if any, lie in the $w\ne0$ chart. Their fibres are either split or cyclic cubic fields. In the field case a normalized coordinate $u$ has trace zero and $\mathrm{Tr}(u^6)=N$.

At 2 a cyclic cubic field is unramified, since there is no tame cyclic ramification of degree three over $\mathbf Q_2$. If it is inert, rescale $u$ by a power of 2 so its residue is nonzero of trace zero in $\mathbf F_8$. Such residues are the roots of $T^3+T+1$. Their sixth powers are their inverses, roots of $T^3+T^2+1$, with trace one. Undoing the scaling gives $v_2(N)\equiv0\bmod6$. If 2 splits, the three normalized 2-integral trace-zero entries include exactly two odd units. Their sixth powers have sum 2 modulo 4. This gives $v_2(N)\equiv1\bmod6$.

If a prime $p>3$ ramifies in the cyclic cubic field, it is totally and tamely ramified, $p\equiv1\bmod3$. Kummer theory gives a uniformizer $\pi$ with $\pi^3\in\mathbf Q_p$. A trace-zero element has the form $a\pi+b\pi^2$, where $a,b\in\mathbf Q_p$. The nonzero summands have distinct valuations mod 3 in the normalized extension valuation. The smaller summand's sixth power lies in the base field. Its trace has the same valuation since 3 is a unit, while all other terms and their traces have higher valuation. Thus $v_p(N)\equiv2$ or $4\bmod6$. Conductor-discriminant and the character description of cyclic cubic fields show that a nontrivial field unramified outside 3 is the real cubic subfield of the ninth cyclotomic field. The prime 2 is inert there since its image modulo 9 has order three after taking the quotient by signs.

Consequently, if $v_2(N)\equiv1\bmod6$ and no $p\equiv1\bmod3$ has $v_p(N)\equiv2,4\bmod6$, every rational quotient point lifts. This holds for every positive rational $N$ satisfying these conditions, without any local solubility assumption. The example above shows that local solubility and the condition at 2 alone do not suffice.

## Reproduction

Run **python3 verify.py** for the elementary checks, and **gp -fq rank.gp** with PARI/GP for the rational rank and torsion computation. The outputs in this directory record both checks.

## A rational parameter for all positive twice-square trace models

For rational $t$, put
$$
h=1-33t^2,\quad k=2t,\quad L=(1+33t^2)/2,\quad U=(h^2+27k^2)/4,\quad V=kU .
$$
The cubic $T^3-UT-V$ has square discriminant $(hU)^2$, and the sixth-power trace of its three real roots is $2U^3+3V^2=2(LU)^2$. Its cyclic ordering gives a rational quotient point. If the cubic splits, the absolute values of the roots provide the three rational sextic bases. For $t\ne0$ they are nonzero. Conversely, for $T^3-UT-V$ of positive sixth-power trace $2M^2$ and nonzero square discriminant, $U>0$ and we may take $k=V/U$, $h=\sqrt{\mathrm{disc}}/U$, $L=M/U$. The relations $4U=h^2+27k^2$ and $4L^2=h^2+33k^2$ give the displayed parameter after rescaling all roots. In the example $t=1/45$. Rescaling $h,k,L$ by 675 gives $(664,30,343)$, respectively.

This parameter yields infinitely many inequivalent cases with a rational cyclic quotient point and empty $C_N(\mathbf Q)$. Choose positive integers $t$ congruent to $1/45$ modulo $7\cdot19^2\cdot6121^2$. At 7 the cubic remains irreducible. At both 19 and 6121, the valuation of $LU$ remains one, so the incompatible reductions apply. The polynomial $8LU=(1+33t^2)(1+42t^2+1089t^4)$ is separable in characteristic zero. Infinitely many primes divide its values by Schur's theorem. Outside its leading coefficient and discriminant, every such prime has a simple root. For any finite list of earlier values, choose a fresh such prime and impose a supplementary congruence modulo its square giving valuation exactly one. The Chinese remainder theorem preserves the three fixed congruences. Thus the classes modulo sixth powers of the resulting $N=2(LU)^2$ are pairwise distinct. The proof of points over every completion above applies to the indicated numerical example. Newly occurring primes in this infinite family require separate local checks.
