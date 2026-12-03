# A genus-four test for a balanced triple of sixth powers

Let $C_N$ be the smooth plane curve over the rationals defined by $x_1+x_2+x_3=0$ and $x_1^6+x_2^6+x_3^6=Nw^6$, where $N>0$. A rational point with $w x_1x_2x_3\ne0$ gives three positive bases, one the sum of the other two. If $N=F^6-A^6-B^6$ for positive rational $F,A,B$, it gives the original five-to-one equation after clearing denominators.

**Lifting theorem.** Suppose $v_2(N)\equiv1\pmod6$. Suppose also that no prime $p\equiv1\pmod3$ has $v_p(N)\equiv2$ or $4\pmod6$. Then every rational point of the genus-four quotient $D_N=C_N/A_3$ lifts to a rational point of $C_N$. This holds for positive rational $N$, without any prior local-solubility hypothesis. For $N$ outside the sixth-power class of 2, every such point gives three nonzero rational bases. [Independent local-field analysis](../r10-pencil-audit/README.md)

**Applications.** We constructed 28 different $N$ from actual pairs $F=A+B$, with $N=(F^6-A^6-B^6)/42^6$, for which $D_N$ and $C_N$ both have points over every completion and neither has a rational point. The 28 all meet the lifting hypotheses. All-height global certificates exploit three elliptic-curve points on a single rational line. [Global proof, controls and rank inputs](../r10-elliptic-selmer/balanced/README.md) · [Input source](search.py) · [Local verification](verified.txt)

## Geometry and reconstruction

On $w=1$, define $u=x^2+xy+y^2$, $v=xy(x+y)$ and $d=(x-y)(2x+y)(x+2y)$, with $x=x_1$, $y=x_2$. Then

$$
2u^3+3v^2=N,\qquad d^2=4u^3-27v^2=2N-33v^2.
$$

The three signed bases are the roots of $T^3-uT+v$. The functions $u,v,d$ generate the cyclic-invariant field: $u,v$ are the elementary symmetric invariants on the trace-zero plane, and the alternating Vandermonde $d$ distinguishes the two orders of the roots up to cyclic permutation. Over the geometric generic point the three orderings with given $d$ form one orbit. No 3-cycle has a fixed point: on $w=1$ all coordinates would be equal and zero; at $w=0$ the two nonconstant projective eigenvectors are proportional to $(1,\zeta_3,\zeta_3^2)$ and its conjugate, with sixth-power sum 3. The plane sextic has genus ten; the unramified degree-three quotient has genus four. On the real locus the ellipse $d^2+33v^2=2N$ bounds all three invariants, so there are no real points at infinity. Equivalently, a real point of the quotient would have a real lift in its odd three-point geometric fibre, whereas $C_N$ has no real point at $w=0$.

If the discriminant $d^2$ vanishes, the polynomial and its derivative give rational repeated roots. At all other points the cubic either splits into rational linear factors or generates a cyclic cubic number field. In the split case its three roots, ordered to give $d$, reconstruct the point. The exceptional case $v=0$ gives a zero base and $N$ in the sixth-power class of 2. Absolute values give positive bases for every $v\ne0$.

The quotient also has the one-parameter equation

$$N z^6=2(r^2+27)^2(r^2+33),\quad r=d/v,\quad z=2u/v.$$

Conversely on $z\ne0$, take $u=(r^2+27)/z^2$, $v=2(r^2+27)/z^3$, $d=rv$. Two Mordell-curve projections are $(-6u,18v)$ on $Y^2=X^3+108N$ and $(22u,22d)$ on $Y^2=X^3-4356N$. [Lean-checked identities](GenusFour.lean) · [Lean output](lean-check.txt)

## Ramification of a nonsplit fibre

Suppose a cyclic cubic field $K$ supplies the roots, and let $x$ be one root, so $\operatorname{Tr}(x)=0$ and $\operatorname{Tr}(x^6)=N$. A ramified prime $p\ne3$ is totally and tamely ramified, so $3\mid p-1$. Normalize the field valuation by $v_K(p)=3$, and put $k=v_K(x)$. A generator of inertia acts on the degree-$k$ leading coefficient by a primitive cube root of unity to the $k$th power (the tame fundamental character). If $3\mid k$, the three leading coefficients agree, contradicting trace zero since $p\ne3$. Sixth powers always have equal leading coefficients, so $3v_p(N)=6k$. This forces $v_p(N)\equiv2$ or $4\pmod6$.

The stated hypothesis eliminates every tame ramified prime. By Kronecker–Weber, the unique cyclic cubic field unramified outside 3 is the maximal real subfield of $\mathbf Q(\zeta_9)$. Indeed every order-three Dirichlet character of 3-power conductor factors modulo 9 and the two nontrivial ones there have the same kernel. The prime 2 is inert in this field, as 2 has order three modulo signs in $(\mathbf Z/9)^*$. In any inert unramified cubic extension at 2 normalize $x$ by $2^{-v_K(x)}$. Its nonzero residue $a\in\mathbf F_8$ has trace zero. It is not in $\mathbf F_2$, so its minimal polynomial is the unique irreducible trace-zero cubic $T^3+T+1$. The inverse $a^{-1}=a^6$ has trace one by the reciprocal polynomial. Therefore $v_2(\operatorname{Tr}(x^6))=6v_K(x)$, inconsistent with $v_2(N)\equiv1\pmod6$.

## The 28 constructed inputs

For the four unordered allocations $(1,42),(2,21),(3,14),(6,7)$ put $A=a^6U$, $B=b^6V$, taking coprime pairs with the extra factors supported on primes splitting completely in the sextic field of $T^6+1+(1+T)^6$. This steers the sweep towards viable values of $AB(6A^4+15A^3B+20A^2B^2+15AB^3+6B^4)$. For each retained $N$, the exact factorization, a simple root at each large prime of valuation not divisible by six, all primes through 397, and the wild unit classes at 2 and 3 are checked without the search program. All other primes have smooth genus-ten reduction and $p+1-20\sqrt p>0$; the real point may be chosen positive. The local certificates apply to the source and hence to its quotient. Finite-height rational reconstruction preceding the all-height proof recovered four planted triples. [First sweep](candidates.jsonl) · [Second sweep](extended.jsonl) · [Local verifier](verify.py) · [Point reconstruction](recover.py) · [Recovery totals](recover.txt)

Use `python3 search.py --gp gp --limit 1800 --cap 160` and `python3 search.py --gp gp --limit 13000 --cap 450 --out extended.jsonl` for the two sweeps; `python3 verify.py --gp gp` checks the published rows. The second sweep is capped at 450 filtered pairs. `python3 recover.py --gp gp --scale 4` replays the bounded reconstruction. The conclusion for the 28 individual curves uses the independent all-height global proof.
