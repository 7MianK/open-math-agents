# All tangents at the 3,043 positive AP seeds of midpoint through 100

For every primitive positive triple $(z-d,z,z+d)$ with $z\le100$, the affine cubic surface $X_1^3+X_2^3+X_3^3=N=\sum(z+id)^6$ has a rational seed $P=((z-d)^2,z^2,(z+d)^2)$. No rational tangent at $P$ has a second affine point with one strictly positive rational square and two strictly negative rational squares. This eliminates one construction for the original five-to-one problem at every tangent slope. The midpoint bound applies only to the three input bases.

Two choices of seed and sign are everywhere locally soluble. They define two genus-17 Hasse failures. The first is the seed $(3,4,5)$ with the coordinate of 5 positive. Its complete number-field descent, local witnesses and positive controls are in [the companion certificate](../r16-ap-tangent-descent/release/README.md). The second has seed $(57,73,89)$ and the coordinate of 73 positive. Its obstruction follows directly from quadratic reciprocity as below.

## Finite census

For tangent direction $D$, the next point is $R_i=P_i-3(\sum P_j D_j^2)D_i/(\sum D_j^3)$. A zero denominator yields only an infinite point. Choose a seed base coprime to 21 as pivot, rotating the indices to put it first. Such a base exists for a primitive three-term arithmetic progression: a prime 3 or 7 can divide at most one term unless it divides both $z$ and $d$. Then $D=(-P_2^2 e-P_3^2 f,P_1^2 e,P_1^2 f)$ gives every projective direction. The three signed numerators and denominator are homogeneous binary cubics with a common scalar content removed. A mixed-square point requires their values to be nonzero and in the same rational square class.

The smallest coordinate of the seed cannot supply the positive coordinate of the new point. For positive $H=R_j$, let $u,v$ denote the absolute values of the two negative coordinates. On the tangent plane $H=N/P_j^2+(P_k/P_j)^2 u+(P_l/P_j)^2 v>N^{1/3}+u+v$. This contradicts $H^3=N+u^3+v^3$.

The program then covers the two integral parameter charts $(t:1)$, $t\in\mathbf Z_p$, and $(1:t)$, $t\in p\mathbf Z_p$. On a ball $r+p^n\mathbf Z_p$, a cubic $g$ varies by a multiple of $p^h$, where $h=\min_{1\le j\le3}(nj+v_p(g^{(j)}(r)/j!))$. If $g(r)\ne0$ and $h>v_p(g(r))+2v_p(2)$, the square class is constant. Two unequal fixed signed classes exclude the full ball. Other balls split into all $p$ children. A nonzero local witness or a work limit leaves a row alive. Only complete coverage with conflicting classes proves an exclusion.

There is an additional necessary test for odd $p>3$ with $v_p(N)$ positive and not divisible by six. Scale the signed coordinate square roots $F,A,B$ to minimum valuation zero, and let $W$ denote the new common denominator. Then $v_p(NW^6)\ge0$ and $v_p(NW^6)\equiv v_p(N)\not\equiv0\pmod6$, hence $v_p(NW^6)>0$. Also $v_p(NW^2)>0$, since $v_p(NW^2)=(2v_p(N)+v_p(NW^6))/3$. Reduction of the cube and tangent-plane equations gives the Fermat plane cubic and its tangent line at $P$. Their intersection consists of $P$ and the possible third point
$$Q_i=P_i(P_{i+1}^3-P_{i+2}^3)$$
in cyclic order. Where the formula gives the zero vector the test accepts everything. Otherwise this is the classical tangent formula (substitution or the chord law on the smooth diagonal cubic). The three nonzero signed squares of any projective representative must all have matching quadratic characters after the assigned signs; vanishing components give no condition. If neither candidate allows that, the seed/sign is excluded.

The machine-readable census records one proof for each rejected seed/sign and retains precisely $(z,d,j)=(4,1,2),(73,16,1)$ with sorted bases numbered from zero. The script constructs the integral cubics directly and checks every primitive triple independently of the earlier preliminary sieve.

## A quadratic reciprocity obstruction for the last seed

Write $q=57^6+73^6+89^6=682611964499$, prime and $q\equiv11\pmod{24}$. In the order $(73,89,57)$ suppose a positive mixed-square point has coordinates $(F^2,-A^2,-B^2)$ in a common square scale, with $F^6-A^6=B^6+qW^6$, where $F,A,B,W$ are nonzero rationals. On the real locus $F^2>A^2$. For any prime $p\ne q$ the quaternion Hilbert symbol
$$(-q,1-(A/F)^2)_p$$
is $+1$. At 3, $-q$ is a square. At 2 the extension by $\sqrt{-q}$ is unramified since $-q\equiv5\pmod8$. At the other primes outside $3q$ it is split or unramified. To check any unramified place, rescale $F,A$ by a common rational factor to minimum valuation zero; apply the same scale to $B,W$. The second entry is the square class of $F^2-A^2$. When this is a unit it is a norm. If it is divisible by $p$, then $F,A$ are units and $F^4+F^2A^2+A^4\equiv3F^4\pmod p$ is a unit. Their product is $F^6-A^6=N(B^3+W^3\sqrt{-q})$. Consequently the valuation of $F^2-A^2$ is even and it is a norm at this place. At the real place its sign is positive.

At $q$ normalize the three rational square roots $F,A,B$ to minimum valuation zero. Now $1+6v_q(W)\ge0$ forces $v_q(W)\ge0$. The projective reduction of the signed squares is therefore on the Fermat cubic and its tangent line. The seed point $[73^2:89^2:57^2]$ cannot have the required signs since $-1$ is a nonsquare. The other point is
$$Q=[53116370860:613411978301:571980446026].$$
It is distinct from the tangent point and all entries are nonzero. Normalizing by the positive entry gives
$$[F^2:A^2:B^2]=[1:570680779296:176047697888]\pmod q.$$
Both differences from 1 are nonsquares modulo $q$. For the ramified character $-q$ a nonsquare unit gives symbol $-1$. This is the only negative place, contradicting quadratic reciprocity in its Hilbert-symbol form.

There is also a Jacobi-symbol formulation. Take $F,A$ coprime integers by rational scaling. At $q$ both are units and $D=F^2-A^2$ is a positive unit. Every odd $p\ne3,q$ with $v_p(D)$ odd must satisfy $(-q/p)=1$ by the norm argument. Quadratic reciprocity for $q\equiv3\pmod4$ gives $(p/q)=(-q/p)$, the exponent at 2 is even, and $(3/q)=1$. Multiplication gives $(D/q)=1$, contradicting the displayed residues.

The four binary cubics of the second seed are irreducible, squarefree, and pairwise disjoint on the projective line. As for the first seed, the degree-eight cover has genus 17. Over every rational parameter including infinity, all four cubics are nonzero, so the obstruction exhausts the rational points of the smooth projective curve. The certificate gives a strictly signed real witness at $(1:4)$ and checks 227 rational nonbranch local directions, comprising every $p\le1199$ together with every divisor of 2, a discriminant or a resultant. At all other primes, good reduction and the Weil bound $p+1-34\sqrt p>0$ provide local points as in the companion certificate.

## Run

Use Python 3 and SymPy, and run the first-seed companion certificate separately.

    python census.py 100 > census100.jsonl
    python verify.py

The captured outputs are census100.jsonl and verified.txt. last-local.json contains the polynomials, factored discriminants and resultants, and local witnesses.

[An independent explicit Brauer–Manin obstruction for the seed (3,4,5)](../r16-ap-tangent-descent-formal-audit/README.md)
