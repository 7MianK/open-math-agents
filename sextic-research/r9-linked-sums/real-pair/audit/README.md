# Independent descent on the last linked curve

Let $S=2451910157011021615957946$ and $D=2438846590886845507798417$. The separate class-number argument supplies $3\nmid h(\mathbb Q(\sqrt S))$. Under this single input, the curve $SU^6+DV^6=Z^6$ has no rational projective point. A certificate using three primes gives the contradiction $s_{13}=0$ for a sign $s_{13}\in\{1,-1\}$ in $\mathbb F_3$.

The independent verifier uses eight explicit pairs of ordinary integers representing elements $A+B\sqrt S$. The largest coefficient has 486 decimal digits. It checks the ideals modulo cubes, the generator for the virtual unit classes, and all finite-field calculations directly. No class-group computation, fundamental unit, GRH assumption, or PARI function is needed to verify these pairs. [Representatives](representatives.jsonl) · [Three-prime derivation](three.py) · [Output](three.txt) · [Separate class number argument](../../../r9-linked-class/README.md)

## The two ratios and the ideal exponents

The coordinates of a rational projective point must all be nonzero. If $U=0$ or $V=0$ one of $D,S$ is a rational sixth power, contradicted by its factorization. If $Z=0$ the real equation with positive coefficients forces all coordinates to vanish. Set $r=Z/U$ and $t=V/U$. Then

$$r^6=S+Dt^6,\qquad \alpha=r^3+\sqrt S,\qquad
   \operatorname{Norm}(\alpha)=Dt^6.$$

The field discriminant is $4S$ since $S$ is squarefree and $S\equiv2\bmod4$. The squarefree factors of $S$ are $2,37,1409,1663681,14134868843801$. The factorization of $D$ consists of the seven primes

$$p_i=(13,17,29,61,277,7537,6060928669),\qquad
   e_i=v_{p_i}(D)=(1,2,2,1,1,1,1).$$

Each $p_i$ splits. At one of its two embeddings the exponent of $(\alpha)$ is $e_i\bmod3$, and at the other it is zero. To see this, a pole of $r$ would give $6v_p(r)=e_i+6v_p(t)$, impossible modulo 6. Thus $r$ is integral, as is $t$ since $0<e_i<6$. Then $r^6\equiv S\bmod p_i$, so $r$ is a unit. Exactly one of the two factors $r^3\pm\sqrt S$ is a unit there, and the other has valuation $e_i+6v_p(t)$.

Outside these seven split primes all exponents of $(\alpha)$ are multiples of three. At a ramified prime the residue degree is one and at an inert prime it is two, so this follows from the norm valuation $6v_p(t)$. At any remaining split prime, a pole of $r$ gives valuation $3v_p(r)$ in both components. If $r$ is integral, $2\sqrt S$ is a unit, so at most one of the two factors can have positive valuation. Its exponent is then $6v_p(t)$.

## Verifying the eight representatives

For each $p_i$ there is an explicit integral $\beta_i$ whose ideal exponents modulo three are $(1,0)$ at its two primes in order of increasing root of $S\bmod p_i$ and zero everywhere else. The eighth element $\eta$ has ideal a cube. Its leading unit has nontrivial cubic character at 61, so $\eta$ is not a cube. These claims are checked as follows.

Write $\beta=g(c+d\sqrt S)$ where $g=\gcd(A,B)$ and $c,d$ are coprime integers. Remove the primes dividing $2Sp_i$ from $g$ and $|c^2-Sd^2|$ and check that both remaining integers are perfect cubes. At a split prime outside that support the two components of $c+d\sqrt S$ cannot both vanish, by coprimality and $p\nmid2S$. Its exponents are therefore multiples of three. At an inert prime outside the support a primitive component is a unit. At the ramified primes test the valuation of the full rational norm, which is the prime-ideal valuation. At $p_i$ lift each square root of $S$ modulo $p_i^{1+v_{p_i}(A^2-SB^2)}$ and directly evaluate both component valuations. The same checks without a distinguished prime certify the divisor of $\eta$.

If $(\gamma)$ is a cube ideal and $3\nmid h(K)$, its ideal cube root is principal. Thus $\gamma$ is a global unit times a cube. The real quadratic unit group modulo cubes has order three, because its torsion consists of $\pm1$ and both are cubes. The class of $\eta$ therefore spans the entire group of elements with cube divisors modulo cubes. Every possible $\alpha$ must be represented by

$$\eta^u\prod_{i=1}^7
\begin{cases}
\beta_i^{e_i}, & s_i=1,\\
\bar\beta_i^{e_i}, & s_i=-1,
\end{cases}
\qquad u\in\mathbb F_3.$$

The ideal exponents distinguish all 128 sign patterns. The nontrivial character of $\eta$ distinguishes the three unit classes, giving exactly 384 candidate classes.

## Three local character equations

At an odd split prime $q\equiv1\bmod3$ put the smaller root of $S$ first. At either embedding, remove the power of $q$ from the value of a representative and take the cubic character of its leading unit. The code encodes the three character values additively using the first integer whose $(q-1)/3$ power is nontrivial. The following are the full pairs for $\beta_1,\ldots,\beta_7;\eta$, in that order.

| $q$ | $p_1$ | $p_2$ | $p_3$ | $p_4$ | $p_5$ | $p_6$ | $p_7$ | $\eta$ |
|---:|---|---|---|---|---|---|---|---|
| 31 | (2,0) | (2,2) | (0,0) | (0,0) | (1,2) | (0,0) | (1,2) | (1,2) |
| 277 | (2,1) | (1,1) | (2,2) | (1,2) | (2,1) | (1,0) | (2,2) | (1,2) |
| 6060928669 | (2,1) | (2,2) | (0,0) | (1,0) | (1,2) | (2,0) | (2,1) | (1,2) |

At 31, $(S,D)\equiv(14,6)$ and the sixth powers are $0,1,2,4,8,16$. A pole of $r$ would imply $D$ is a sixth power modulo 31 by cancelling the common denominator valuation in $r^6=S+Dt^6$. Thus $r$ is integral. Enumerating the sixth powers forces $r\equiv0\bmod31$. Both components of $\alpha$ have character 2, since the two roots are 13 and 18.

At each of the support primes $q=277,6060928669$, the unit component of $\alpha$ at the embedding with root $r_0$ is $2r_0\bmod q$. Its character is the same for the two roots because $-1$ is a cube. The root pairs are $(76,201)$ and $(861686234,5199242435)$, giving target characters 0 and 1 respectively. If $q=p_j$, the unit component is the second embedding for $s_j=1$, and the first for $s_j=-1$.

For each pair of characters $(x_i,y_i)$ write $a_i=(x_i+y_i)/2$ and $b_i=(x_i-y_i)/2$ in $\mathbb F_3$. With $\tau=1$ for the first embedding and $-1$ for the second, the candidate character is $A+\tau B$, where

$$A=\sum e_i a_i,\qquad B=u+\sum e_i b_i s_i.$$

At 31 the constant $A$ already equals the required character and $B=0$. At the two support primes one requires $A-s_jB=\chi(2r_0)$, equivalently $B-(A-\chi(2r_0))s_j=0$. This gives

$$\begin{aligned}
31:\quad &u+s_1+s_5+s_7=0,\\
277:\quad &u-s_1+s_4+s_5-s_6=0,\\
6060928669:\quad &u-s_1-s_4+s_5+s_6-s_7=0.
\end{aligned}$$

Adding the equations forces $-s_1=0$. Both signs for $s_1$ are nonzero in $\mathbb F_3$.

## Independent checks and controls

The separate enumeration verifies the original comparisons at $7,19,31,271,13,61$, obtaining $384,128,64,20,14,4,0$ classes. At 13 and 61 the unit component has target character 1. Both support primes alone leave 44 classes. The alternate three-prime proof leaves $384,128,48,0$.

Four planted positive equations in $\mathbb Q(\sqrt2)$ preserve the exact expected class, including a nonintegral $r=19/7$ with a pole at a comparison prime, and $r=51/2$ with the support exponent $v_{31}(D)=2$. A fifth control keeps the original field and all seven primes. The sign change $D\mapsto-D$ gives the exact point $(r,t)=(4853,1)$. Its element $4853^3+\sqrt S$ matches candidate 170, which survives all nine tested primes. The verification explicitly recovers a rational algebraic cube root of its quotient by candidate 170 and confirms its cube using exact integer multiplication. [Enumerated comparisons](verification.txt) · [Four controls](controls.txt) · [Same-field control](same-field.txt)

Run `python verify.py`, `python three.py`, `python controls.py`, and `python same_field.py` in this directory. The optional discovery scripts `compact.gp` and `build.py` reproduce the stored pairs with PARI; their output is only a source of candidate algebraic integers. The unconditional arithmetic checks of the integers themselves are in `verify.py`.
