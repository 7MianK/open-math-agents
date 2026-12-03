# A genus-17 Hasse failure for the tangent at the positive seed (3,4,5)

The cubic surface $X^3+Y^3+Z^3=20450$ has the rational point $P=(16,25,9)$. No rational tangent line at $P$ has a third point whose coordinates are a positive square and two negative squares, in any order. The sign choice $(-,+,-)$ defines a smooth projective genus-17 curve having points over every completion of $\mathbf Q$ and no rational point. The statement concerns lines tangent at this one point. It leaves the original five-term problem open.

## The source and its local points

Use the tangent direction $D=(-625e-81f,256e,256f)$, $s_2=\sum P_iD_i^2$ and $s_3=\sum D_i^3$. The third point has coordinates $R_i=P_i-3s_2D_i/s_3=G_i/G_4$ where the four binary cubics are $(P_is_3-3s_2D_i,s_3)$ divided by their common content. For $s_3=0$ the new cubic point is at infinity, since $s_2$ is positive. The explicit coefficients in init.gp agree with the included generator local_points.py.

If the positive coordinate is in position $j$, homogenize the rational square roots as $R_i=\epsilon_i U_i^2/W^2$. They satisfy $\sum\epsilon_iU_i^6=20450W^6$ and $\sum\epsilon_iP_i^2U_i^2=20450W^2$. With primitive coordinates over $\mathbf Z_3$ the first equation modulo 9, where $20450\equiv2$, forces $3\mid W$, the positive base a unit, and exactly one negative base a unit. Scale the positive base to 1. Modulo $3^6$, the unit negative base then has sixth power 1. The short finite check in signs.py tests the squares of the two negative bases and $W$ in the second equation. It leaves just $j=2$, the coordinate at 25.

Write $\sigma=(-1,1,-1,1)$. The locus in question is the cover of the projective parameter line adjoining $\sqrt{\sigma_i G_i/G_4}$ for $i=1,2,3$. The four cubics have distinct simple roots and no two share a root. Their leading coefficients are nonzero. Valuations at any one root of each numerator show geometric degree 8. All twelve branch points have cyclic inertia of order two; at a denominator root all three signs change together. Riemann–Hurwitz gives genus 17. All four cubics are irreducible over $\mathbf Q$, so a rational point on the complete curve must lie away from every branch point. The parameter $(1:0)$ is included by the reciprocal chart.

The script local_points.py gives explicit nonbranch local witnesses at 201 primes, including all $p\le1199$ and every prime dividing 2, a binary discriminant or a pairwise resultant. At the other primes the eightfold cover has smooth reduction: its disjoint branch divisors have simple tame inertia, with the unit factors splitting étale locally. The Weil bound then yields a smooth residue point because $p>34^2$, which lifts by Hensel. Nearby local points avoid the finite branch locus. The real direction $(-3:1)$ has the required signs.

## The denominator supplies a finite global label

Put $g(t)=-G_4(t,1)$, $a=227363409$ its leading coefficient, and let $\theta$ be a root of the monic integral cubic $a^2g(t/a)$. Its field $K$ has reduced defining polynomial $t^3-t^2+35267t+1305577$ and discriminant $-33061392300$. For an integral primitive representative $(e,f)$ set $w=ae-\theta f$. Then
$$
 N_{K/\mathbf Q}(w)=a^2g(e,f)=-a^2G_4(e,f),\qquad
 \xi=wN(w)\bmod K^{*2}.
$$
Scaling $(e,f)$ by a rational number multiplies $wN(w)$ by its fourth power.

Take $S=\{2,3,5,7,13,17,37,41,61,193,409\}$. It contains all divisors of $a$, of the index of $\mathbf Z[\theta]$, and of the gcd of the three resultants $\operatorname{Res}(G_i,G_4)$. At a rational point all four $\sigma_iG_i$ have the same square class. For $p\notin S$, odd valuation of $G_4(e,f)$ would imply $p\mid G_i(e,f)$ for all four forms, which would force $p$ to divide the resultant gcd. Thus $v_pN(w)$ is even. If any ideal over $p$ divides $w$, then $f$ is a unit modulo $p$. The factorization of the monogenic order at $p$ gives exactly one possible ideal $(p,\theta-ae/f)$, of residue degree one. Its valuation equals $v_pN(w)$, including when that prime is ramified. Every valuation of $w$ and $\xi$ over $p$ is consequently even.

PARI's bnfcertify certifies $\operatorname{Cl}K\cong C_6\times C_3$. The $S$-class group is trivial by bnfsunit, so every square class of even valuation outside $S$ has an $S$-unit representative. There are 25 prime ideals over $S$, one fundamental unit and one sign generator. The 27 bnfunits classes therefore generate the required group. Project each by $u\mapsto uN(u)$, using $w$ as input. The projection kills exactly the rational classes, a space of dimension $|S|+1=12$; indeed $uN(u)\sim1$ implies $u\sim N(u)$, and rational $S$-unit classes embed because the field degree is odd. This leaves 15 dimensions. The explicit local column computations also find dimension 15.

## Necessary local conditions on the global labels

At each prime the two parameter charts are $(t:1)$ with $t\in\mathbf Z_p$, and $(1:t)$ with $t\in p\mathbf Z_p$. For each completion $K_\mathfrak p$, use valuation parity and the parity of the discrete logarithms on even-order cyclic factors of the units modulo $\mathfrak p^{1+2v_\mathfrak p(2)}$. These determine the square class. The script allows **all** rational scalar classes when comparing the tuple of local classes of $w$ with the labels $\xi$; one permitted scalar is $N(w)$. On a ball $t+p^n\mathbf Z_p$ Taylor's formula bounds the change of $G_i$ by the minimum of $v_p(G_i^{(j)}(t)/j!)+nj$ for $1\le j\le3$. If this exceeds $v_p(G_i(t))+2v_p(2)$ its square class is constant. Two different fixed classes among the signed forms exclude the ball. The same test on $w$, linear in $t$ in either chart, gives each stable local field component. At the maximum depth the code retains every assignment to unstable components.

One shortcut treats a ball where only one local component of $w$ can change, its local field degree is one, and all three numerator square classes are fixed. Any admissible point there must have the same class of $G_4$ as those three signed numerators. Thus the class of $N(w)=-a^2G_4(e,f)$ is fixed. The other field components contribute fixed norms; for the remaining component the local norm is the identity. Its square class is therefore forced as well. The implementation uses this shortcut only when the center actually satisfies all three nonzero square tests, so its tuple gives that forced class directly.

In one PARI session verify.gp computes the full array of local columns on the **same** 27 global generators. It records local allowed sets, then repeats with two independently normalized rational twists, planted at $(0:1)$ and $(1:0)$. The corresponding exact global labels 7977 and 0 round-trip through both the finite column space and all local filters. In the target, the intersection of the six conditions at $2,3,7,17,19,193$ is empty. This proves emptiness of the complete genus-17 curve over $\mathbf Q$.

## Reproduction

Use PARI/GP, Python 3 and SymPy. Run from this directory.

    python local_points.py
    python signs.py
    gp -fq -s 256M verify.gp > arithmetic.txt
    python verify.py > intersection.txt

Read arithmetic.txt for the complete local columns and accepted sets; intersection.txt records the finite intersection and both planted rational points.

[An independent explicit Brauer–Manin obstruction for the seed (3,4,5)](../../r16-ap-tangent-descent-formal-audit/README.md)
