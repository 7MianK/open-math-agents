# A square-class obstruction for the last arithmetic-progression target

Put $N=16829761372931924273=740945129\cdot22713910537$. The projective curve
$$
 (z-d)^6+z^6+(z+d)^6=Nw^6
$$
has no rational point. An explicit quaternion algebra gives a Brauer–Manin obstruction on its genus-109 covering. Its local Hilbert symbols are $-1$ at exactly 5, 23, and 103. This closes row 45 in the earlier list of 3,821 prescribed targets. The obstruction proved here applies to this individual curve after the previously checked sixth-power descent. The original unrestricted question asks for five positive sixth powers adding to a sixth power. An exhaustive result for a prescribed list of arithmetic-progression targets leaves that question open.

**Consequence for the five-term equation.** Suppose three left bases form a nonconstant arithmetic progression, and call the other two $A,B$. Any positive integer solution then has
$$
F/\gcd(F,A,B)>100{,}000.
$$
There is no bound on the center or common difference. After dividing by $\gcd(F,A,B)$, the [normalized endpoint enumeration](../../r12-ap-reverse/README.md) obtains 1,208,114 eligible triples within the bound, 22,123 after local checks and 3,821 after bad-prime root tests. The [first descent](../../r13-ap-cubic/replay.txt) leaves four rows; the [paired elliptic tests](../../r13-ap-selmer/README.md) remove three. The five-place obstruction below eliminates the last one. This argument applies to each possible choice of three terms in arithmetic progression.

## Passage from the original search to a conic over a cubic field

In the original equation, take three summands in arithmetic progression. After scaling write these as $z-d,z,z+d$. For each of the 3,821 earlier choices of the other two summands and the right-hand side $(A,B,F)$, the residual is $F^6-A^6-B^6=(21c)^6N$ for an integer $c>0$. Thus a solution on its row requires a rational point on the displayed curve. Earlier sixth-power descent excluded 3,817 rows, and elliptic quotient calculations excluded three further rows. The standalone computation below treats the remaining row. [Sixth-power descent and row data](../../r13-ap-cubic/README.md) · [Elliptic quotient calculations](../../r13-ap-selmer/README.md)

Let $K=\mathbf Q(\theta)$, where $\theta$ has polynomial $X^3+30X^2+60X+12$. Put
$$
 \gamma=11551489899071508\theta^2+343943789306256911\theta+615647778528778658,
 \qquad \operatorname{Nm}\gamma=4N .
$$
The preceding descent and identification of its six surviving representatives prove that any rational point on this row lifts to the covering
$$
 \gamma w^2\beta^6=(2d^2-\theta z^2)\operatorname{Nm}(\beta)^2,\qquad [\beta]\in\mathbf P(K).
$$
Concretely the six classes differ by $s^2\kappa^6$, with $s\in\mathbf Q^*$ and $\kappa\in K^*$, and equality of norms gives $s^2\operatorname{Nm}(\kappa)^2=1$. Replacing $\beta$ by $\beta/\kappa$ identifies their coverings. [Covering and identification of all six classes](../../r13-ap-cubic/torsor/README.md)

At a rational point, $w\ne0$ since the real sum of three even powers vanishes only when $d=z=0$. A projective representative $\beta$ is a nonzero field element, so its norm is nonzero. Scaling $(d,z,w)$, choose coprime integers $d,z$ and rational $w$. Then
$$
 A=2d,\qquad h=\frac{w}{\operatorname{Nm}\beta}\beta^3\in\mathbf Q^* K^{*3},
 \qquad A^2-2\gamma h^2=2\theta z^2 .
$$
These implications cover $d=0$ and $z=0$ as well. On the smooth projective covering, the map to the projective $\beta$-space extends at boundary points by properness, and the homogeneous identity persists. Equivalently, on the base, $z=0$ or $d=0$ would already require $N$ to equal $2$ or $3$ modulo rational sixth powers, contrary to its two prime factors. A finite rational $d/z$ cannot be a branch root since then $2(d/z)^2$ would be a root of the irreducible cubic.

## The global square class

Two explicitly stored elements $u,T\in K$ obey
$$
 u^2-2\gamma=2\theta T^2,\qquad T\ne0,\qquad u/T\notin\mathbf Q.
$$
Their coordinates have common denominator $5^3 19^8 740945129^8 22713910537^5$. One can find them by taking a relative norm from $K(\sqrt{2\theta})$. Only direct substitution in the cubic field is used by the certificate. [Exact coordinates](tangent-input.gp)

Define $j=u A-2\gamma h-2\theta Tz$ and $j'=u A+2\gamma h-2\theta Tz$. Neither can vanish, since
$$
 jj'=2\theta(TA-uz)^2.
$$
If $z\ne0$, then $TA=uz$ would give $u/T=A/z\in\mathbf Q$. If $z=0$, then $TA\ne0$ because $A\ne0$. Thus $j$ defines an element of $K^*/K^{*2}$.

Here is the local valuation property used in the proof. At a prime $v$ over an odd rational prime with $2\gamma\theta$ a unit, the conic $X^2-2\gamma Y^2-2\theta Z^2=0$ has smooth reduction. Write $m_v=\min(v(u),0,v(T))$. Its points $P=(u,1,T)$ and $Q=(A,h,z)$ have primitive local integral representatives $P_0=\pi^{-m_v}P$ and $Q$ respectively. Indeed $A,z$ are integral and one is a unit by coprimality, and the conic equation makes $h$ integral. The pairing $J(P,Q)$ defined by the diagonal matrix $J=\mathrm{diag}(1,-2\gamma,-2\theta)$ equals $j$. We claim
$$
 v(j)\equiv m_v\pmod 2.
$$
If the reductions of $P_0,Q$ are distinct projective points, their pairing is a unit because a tangent line to a smooth conic meets it only at its point of tangency. If the reductions coincide, choose a third integral conic point $R$ with different reduction. Such a residue point exists because a nonsingular conic with a point over a finite field of odd cardinality $q$ has $q+1$ points; it lifts by smoothness. The Gram determinant gives
$$
 2J(P_0,Q)J(P_0,R)J(Q,R)=\det(J)\det(P_0,Q,R)^2 .
$$
The last two pairings and $2\det(J)$ are units. Since $j\ne0$, this proves even valuation of $J(P_0,Q)$ also in this case.

Let $S$ consist of all primes of $K$ above
$$
 2,3,5,19,3391,740945129,22713910537 .
$$
Outside $S$, $2,\theta,\gamma$ are units: the norms of $\theta$ and $\gamma$ are $-12$ and $4N$. Both $u$ and $T$ are integral there, so $m_v=0$. Hence $j$ has even valuation outside $S$. For the auxiliary $S$-unit verification the computation certifies the cubic field by PARI's unconditional `bnfcertify` and computes the trivial class group of $\mathcal O_{K,S}$. Therefore the ideal of $j$ over $\mathcal O_{K,S}$ is the square of a principal ideal. Its global square class has an $S$-unit representative. The 13 finite primes in $S$, the two fundamental units, and torsion yield dimension 16 modulo squares. [Field, class group and full $S$-unit basis](setup.gp)

## Five necessary conditions on the same class

At an unramified good prime $p$, normalize the coprime rational pair modulo $p$ to $(d,z)=(r,1)$ or $(1,0)$. For each factor of $K\otimes\mathbf F_p$, write
$$
 h_i^2=(2d^2-\theta_i z^2)/\gamma_i .
$$
A nonsquare excludes the direction. For each nonzero $h_i$ there must be a common scalar $a\in\mathbf F_p^*$ such that all $h_i/a$ are cubes in their respective residue fields. To see this, write $h=a_0 b^3$ with $a_0\in\mathbf Q^*$. A unit component forces $v_p(a_0)$ to be divisible by 3 since the local field factor is unramified, so one can absorb a rational power of $p^3$ and reduce $a_0$ as a unit. A rational projective rescaling also multiplies $h$ by a common rational scalar. Vanishing components impose no cubic condition in this test, and changing a square-root sign preserves the cubic condition. If every component vanishes, the cubic test imposes no restriction either.

For each admitted direction compute both signs of $j_i=u_i 2d-2\gamma_i h_i-2\theta_iT_i z$. Their product is $2\theta_i(T_i 2d-u_i z)^2$. Thus the unit square characters of their local lifts differ by the character of $2\theta_i$. This also determines the class when one reduction vanishes: its valuation is even by the preceding lemma, and the opposite value is a unit. Both residue values cannot vanish. They would force $h_i=0$ and a reduced conic point on the tangent at $(u_i,1,T_i)$ with middle coordinate zero, incompatible with projective equality. The code admits each sign independently and all effects of a common rational unit on square characters. A rational nonsquare flips the bit precisely in the factors of odd residue degree.

At 23 the two surviving $r$ are 9 and 14. The quadratic factor always gives a nonsquare, for the bit mask $2$. At 103 the surviving $r$ are 18 and 85. The first two degree-one factors have different square characters, for the bit mask $3$. The infinity chart was tested at both primes. Factor order is the output order of `idealprimedec`. [Directions and reduced classes](good.txt) · [Finite-field computation](good.gp)

At each of 5, 3391 and 740945129 use only primes with $v(\gamma)=0$, applying the valuation lemma there. A rational projective rescaling can shift the parity vector by the ramification-index vector. The proof permits this extra shift. At 5 the two parities must differ. At 3391 the first prime in the list is ramified, and its parity must be zero. At 740945129 the two primes where $\gamma$ is a unit must give equal parities. No restriction at its third prime is used. No local restriction is taken at 2, 3, 19 or 22713910537; all their prime ideals are included in $S$. [Exact local valuations and ramification indices](valuation.gp)

## An explicit reciprocity obstruction

Take the totally positive algebraic integer
$$
 a=-121\theta^2-3438\theta-767,\qquad \operatorname{Nm}_{K/\mathbf Q}a=(23\cdot103)^2.
$$
Its only prime ideal divisors are the degree-two place over 23 and two of the three degree-one places over 103, of valuation one in each case. At every place of $K$ consider the quadratic Hilbert symbol $(a,j)_v$. The following computation uses only the cubic field, the stated tangent, and arithmetic over its completions.

* At a real place $a>0$. At the unique place over 2, let $b=-3\theta^2-87\theta-93$. This is a unit, and $v(a-b^2)=9>2v(2)=6$. Hensel's lemma makes $a$ a square there. At the places over 3, 19, and 22713910537, the residue of $a$ is a nonzero square.
* At 5, both residues of $a$ are nonsquares. The minima $m_v$ over the degree-one and degree-two places are $-3,0$. For odd residue characteristic a nonsquare unit has symbol $(-1)^{v(j)}$. Their product is $-1$.
* At 3391 the residue of $a$ is a nonsquare only at the ramified place, where $m_v=0$. At 740945129 it is a nonsquare only at the two places with $v(\gamma)=0$, at both of which $m_v=0$. Both rational primes give product $+1$. This avoids any use of a smooth-conic argument at a place with $v(\gamma)>0$.
* At 23 and 103, $j$ has even valuation everywhere by smoothness and integrality of the tangent base. Consequently at each prime dividing $a$, the symbol is precisely the quadratic character of the unit part of $j$. The finite-field directions above give $-1$ at each rational prime after taking the product over the relevant factors. At every other finite place both $v(a)=0$ and $v(j)$ is even, so its symbol is $+1$.

Thus $\prod_v(a,j)_v=-1$, contrary to quadratic Hilbert reciprocity for two nonzero elements of a number field. Directly checking this contradiction requires no class-number or $S$-unit computation. [Hilbert-symbol verifier](reciprocity.gp) · [Complete list of local outputs](reciprocity.txt)

The calculation also identifies a genuine Brauer–Manin obstruction on the smooth projective genus-109 curve $C$. On its function field take
$$
 \mathcal B=\operatorname{Cor}_{K/\mathbf Q}(a,j/z).
$$
Here $(a,b)$ denotes a quaternion algebra and $h/z=(w/z)\beta^3/\operatorname{Nm}\beta$ is a rational function on $C_K$. On the chart $z\ne0$, use the formula for $j$ with $z=1$. The conic and its tangent base have smooth reduction along every closed geometric divisor on this chart, as the residue characteristic there is zero, all nonzero constants are units, and the conic point has integral coordinates. The same Gram-determinant argument gives even divisor order of its tangent function, so the symbol is unramified. At $z=0$ the chart $d\ne0$ applies. Replacing $j/z$ by $j/d$ changes the corestriction by $(\operatorname{Nm}a,d/z)=0$ because the norm is a square. The first coordinate $2$ of the conic point on the $d=1$ chart ensures integral primitiveness there as well. Purity for a smooth curve now puts $\mathcal B$ in $\operatorname{Br}(C)[2]$.

For a local point away from zeros and poles, corestriction sums precisely the local invariants in the preceding calculation. Rescaling $(d,z)$ by a common local scalar contributes its symbol with the square $\operatorname{Nm}a$, hence changes no rational-place product. This permits locally primitive integral coordinates. Points on the exceptional divisors have the same evaluation by continuity on the smooth local curve: their complement is dense locally. All places together give invariant $1/2$ for every adelic point, while the previously checked covering has an adelic point. This proves $C(\mathbf A_{\mathbf Q})^{\mathcal B}=\varnothing$. The class is constructed on this covering. The implication for its genus-ten base uses the lifting theorem above.

## Independent global square-class check

Each condition is a linear functional on $S$-unit exponents modulo 2, with a required bit. Pack the functional's 16 evaluations on the basis, in the order emitted by `bnfunits`, into an integer with the first evaluation in its least significant bit. The following five rows give a contradiction.

| Place | Functional on the 16-dimensional space | Required bit |
|---:|---:|---:|
| 23 | 22471 | 1 |
| 103 | 19591 | 1 |
| 5 | 7424 | 1 |
| 3391 | 64 | 0 |
| 740945129 | 1536 | 0 |

The bitwise XOR of the middle column is zero, so the sum of the five evaluations must be zero on every global class. The required bits sum to one. Consequently the genus-109 covering has no rational point, even though it is everywhere locally soluble. The preceding lifting theorem gives the same absence of rational points on the row-45 genus-ten curve. This argument makes no assumption on the rational rank of the earlier ternary cubic's Jacobian, or on finiteness of a Tate–Shafarevich group.

## Reproducibility and positive control

For the reciprocity proof alone, run the following from this directory with PARI/GP 2.17. This path performs no class-group computation.

    gp -fq reciprocity.gp

For both proofs and the positive control run Python 3.10 or newer with PARI/GP on the command path.

    python check.py --gp gp

For an executable elsewhere, pass its path as the argument to `--gp`. The verifier recomputes the certification, all square-class characters, the five linear functionals and their XOR. The supplied output was obtained with PARI/GP 2.17.2. [Verifier](check.py) · [Output](results.txt)

The positive control uses the genuine progression $(1,4,7)$ with $(d,z,w)=(3,4,1)$, $N=121746$, $\gamma=18-16\theta$ and $\beta=h=1$. A different tangent point is $u=(6+28\theta)/(1-2\theta)$, $T=(16+8\theta)/(1-2\theta)$, giving the explicit nonzero $j=8\theta\gamma/(1-2\theta)$. The same code constructs its $S$-unit representation and accepts it at all 62 good-prime and valuation checks used for the control.

[Independent field basis, local arithmetic and controls](../../r15-ap109-audit/formal-review.md) · [Independent Hilbert-symbol replay](../../r15-ap109-audit/reciprocity.py)
