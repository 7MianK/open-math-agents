# Density of Brauer–Manin obstructions in the free genus-four twist family

Fix the genus-four quotient $C_N$ of $x_1+x_2+x_3=0$, $\sum x_i^6=Nw^6$ by cyclic coordinate permutation, for positive integers $N$. Write $E(B)$ for the number of $N\le B$ for which $C_N$ has points everywhere locally. The following assertions concern freely varying $N$. Representability as a residual of a prescribed Euler seed is an additional condition.

1. $E(B)\asymp B/\sqrt{\log B}$.
2. One fixed parameter $q_0=75265061888692065153457$ gives algebraic Brauer classes obstructing $\gg B/\sqrt{\log B}$ locally soluble twists. These twists may be chosen squarefree, hence distinct modulo rational sixth powers.
3. Among all $N$ counted by $E(B)$, the proportion obstructed by a single algebraic Brauer class of order three tends to one. In this last statement the class parameter may depend on $N$.

Write $\tau_N$ for the degree-three étale torsor over $C_N$ and $\mathcal A_a=\tau_N\cup a$ for a nonzero rational Kummer parameter $a$. Write $J=\mathbf Q(\sqrt{-33})$ and $L$ for the $S_3$ splitting field of $G(U)=U^3+15U^2+15U+33$. Its unique quadratic subfield is $J$. The detailed [quotient and local-character calculations](CYCLIC-LIFTS.md) give the following facts.

- A prime $p\ne3$ at which a local character $\tau_N(P_p)$ ramifies must satisfy $p\equiv1\bmod3$ and $v_p(N)\equiv2,4\bmod6$. At such primes the unit-character has order three. All other tame characters are unramified.
- If $q\nmid66$, $v_q(N)=1$, and Frobenius of $L$ has order three, then at every local point $\tau_N(P_q)$ is nontrivial and unramified. Hence $\mathcal A_q$ has invariant $1/3$ or $2/3$ there.
- At primes splitting in $J$ there is a local point at infinity for all twists. If $p>64$ and $6\mid v_p(N)$, scaling away a sixth power gives good reduction and local solubility by the genus-four Weil bound.

The first two statements apply to points at infinity by continuity of the finite torsor class and density of affine points in a smooth local neighborhood.

## One fixed class on a set of the full order of magnitude

Take $N_0=4290108527655447713747049=3\cdot19\cdot q_0$. Its local solubility and the obstruction from $\mathcal A_{q_0}$ are verified in [row 3](CYCLIC-LIFTS.md). Let $S$ be the primes up to 64 and all prime factors of $N_0$. Put $M=\prod_{p\in S}p^{k_p}$ with $k_2=3$, $k_3=2$ and $k_p=1$ otherwise. In particular $132\mid M$, and every integer $m\equiv1\bmod M$ is a sixth power in $\mathbf Q_p^\times$ for all $p\in S$. At 2 the odd squares are $1\bmod8$ and the cube map on principal units has no further restriction. At 3 principal units $1\bmod9$ are cubes and squares. For $p>3$ Hensel's lemma suffices.

Choose squarefree $m$ supported on primes splitting in $J$ outside $S$, with $m\equiv1\bmod M$. At $S$ the local twists $C_{N_0m}$ are isomorphic to the original using the sixth root of $m$. At new primes of $m$ the point at infinity exists because they split in $J$. Everywhere else outside $S$ the twist has good reduction and the stated Weil bound applies. Positivity gives the real point, for example $V=0$ in the quotient equations. Moreover $N_0m$ is squarefree. Every local character away from 3 is therefore unramified. The parameter $q_0\equiv-1$ or $1\bmod9$ is a cube at 3, and is a unit at every other prime except itself. Consequently its class has zero local invariant everywhere except $q_0$, where the invariant is always nonzero. This verifies the fixed obstruction throughout the family.

To count such $m$ without losing a logarithmic exponent, start with the squarefree numbers supported on the splitting primes outside $S$. Their multiplicative indicator has Frobenian mean $1/2$ on primes. For each unit residue $r\bmod M$ whose quadratic character of $J$ is $+1$, choose one prime $d_r$ in the class $r^{-1}$ modulo $M$, outside $S$. Dirichlet's theorem gives such primes, all split in $J$ since its discriminant $-132$ divides $M$ up to sign. Exclude this finite list from the initial squarefree numbers $t$. For each such $t$, put $m=t\,d_{t\bmod M}$. The two factors are coprime, $m$ is squarefree, and $m\equiv1\bmod M$. The multipliers are bounded in size and each output has at most $\varphi(M)$ preimages. Removing finitely many allowed primes does not change the exponent. The Frobenian mean-value theorem thus supplies $\gg B/\sqrt{\log B}$ twists of size at most $B$. [Loughran–Matthiesen, Lemma 2.8](https://arxiv.org/pdf/1904.12845)

For the complementary upper bound the conic identity $D^2+33V^2=2N$ requires every inert prime $p\nmid66$ of $J$ to have even valuation. Its left side has valuation twice the smaller of the valuations of $D,V$ there. Let $\mathcal C$ be the positive integers satisfying these parity conditions, and $A(x)$ their counting function. Its multiplicative indicator again has Frobenian prime mean $1/2$, so $A(x)\ll x/\sqrt{\log(2x)}$ for all $x\ge1$. Since all everywhere-soluble twists belong to $\mathcal C$, this proves the first two assertions. [Loughran–Matthiesen, Lemma 2.8](https://arxiv.org/pdf/1904.12845)

## Density one when the class parameter can vary

Fix $Y>64$. If $N\in\mathcal C$ and $p^2\mid N$ then $N/p^2\in\mathcal C$, even if $p$ is inert. Therefore the number of $N\le B$ in $\mathcal C$ divisible by $p^2$ for some $p>Y$ is at most

$$
 \sum_{Y<p\le B^{1/4}} A(B/p^2)
 +\sum_{B^{1/4}<p\le\sqrt B} B/p^2
 \ll \frac{B}{Y\sqrt{\log B}}+B^{3/4}.
$$

Both implied constants are absolute for the fixed field $J$, independently of $Y$. Consider a remaining $N$. Every possible tame ramification prime of its local torsor characters is now at most $Y$.

Let $F_Y$ be the compositum of the cubic subfield of $\mathbf Q(\zeta_9)$ with the cubic subfields of $\mathbf Q(\zeta_p)$ for primes $p\le Y$ congruent to 1 modulo 3. This is abelian of 3-power degree. Its intersection with $L$ is trivial since $S_3$ has no nontrivial abelian quotient of 3-power order. Let $\mathcal P_Y$ be the primes $q>Y$ which split in $F_Y$ and have Frobenius a 3-cycle in $L$. Their Chebotarev density is $\delta_Y=1/(3[F_Y:\mathbf Q])>0$. All these primes split in $J$.

If such a $q$ divides the remaining $N$, then $v_q(N)=1$. At each possible tame ramification prime $p$, splitting in the cubic subfield of $\mathbf Q(\zeta_p)$ says that $q$ is a cubic residue modulo $p$ and hence a cube in $\mathbf Q_p^\times$. At 3 it is also a cube, since splitting in the cubic field of conductor 9 says $q\equiv\pm1\bmod9$. Thus $\mathcal A_q$ has zero contribution at every possible ramification place. All unramified places outside $q$ give zero since $q$ is a unit. At $q$ the character is necessarily nontrivial unramified, giving an invariant $1/3$ or $2/3$ for every local point. This single class obstructs every adelic point if $C_N$ is locally soluble.

The elements of $\mathcal C$ divisible by no prime of $\mathcal P_Y$ have a bounded multiplicative indicator with prime mean $1/2-\delta_Y$. Their count is $O_Y(B(\log B)^{-1/2-\delta_Y})$ by the same Frobenian theorem. At fixed $Y$ this is $o_Y(B/\sqrt{\log B})$. Combining with the large-square bound, dividing by $E(B)\gg B/\sqrt{\log B}$, first sending $B$ to infinity and then $Y$ to infinity, proves the relative-density-one assertion. It asserts no uniform saving in a fixed positive power of $\log B$. [Loughran–Matthiesen, Lemma 2.8](https://arxiv.org/pdf/1904.12845)

## Concrete new twist

For the row above the protected modulus is

    M = 105932607382083389324143894635093747584755972680.

The integer $\ell=8M+1=847460859056667114593151157080749980678047781441$ is prime by PARI's primality proof. It splits in $J$, is coprime to $N_0$, and is 1 modulo 8, modulo 9 and modulo every other protected prime. Hence the squarefree twist

    N = 3635699058293219047075366499751855882323558338779704247372782211510717609

has local points everywhere and is obstructed by $\mathcal A_{75265061888692065153457}$. The [certificate output](checked-brauer-family.txt) includes each protected prime. Reproduce it, including the prime proof, with Python 3, SymPy and PARI/GP.

    python brauer_family.py gp
