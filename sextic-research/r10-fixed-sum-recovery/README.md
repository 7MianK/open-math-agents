# Direct rational reconstruction on the fixed sum $3/2$

**For all 437 actual residuals, $1+X^6+Y^6=NW^6$ has no positive rational solution with $X+Y=3/2$, at any denominator.** Equivalently, no positive representation $x^6+y^6+z^6=N$ from this list has $2(x+y)=3z$, including permutations. The local certificate here eliminates 431 cases. Independent two-quotient Selmer certificates eliminate five of the last six; for index 336 the reciprocal quotient has rank zero and trivial torsion, excluding the two remaining nonzero labels. [Standalone local certificate](fixed-3-2-local-cert.json) · [Standard-library verifier](verify_local.py) · [Independent arithmetic certificates](../r10-elliptic-selmer/) · [Rank-zero supplement for index 336](../r10-elliptic-selmer/rankzero-3-2-336.json)

For an independent constructive test, put $c=2(X-Y)$, swapping $X,Y$ so $c\ge0$. Before applying the all-height Selmer step, exact rational reconstruction directly covered the following bounds for each of the six residuals that passed the local tests. The denominator is that of $c$ in lowest terms.

| Seed index | Certified through denominator |
|---:|---:|
| 19 | 4,391,682,125,056,074 |
| 113 | 6,196,802,747,486,247 |
| 192 | 6,582,468,186,733,137 |
| 318 | 52,515,166,235,163,355 |
| 336 | 568,327,715,740,407,571 |
| 394 | 4,466,827,652,484,912,795 |

The stronger search combined 181,248 complete Chinese-remainder classes and tested 1,302,687 rational directions. The planted nonintegral triple $(706,12968/13,14764/13)$ was constructed on this very fixed sum and recovered from its integer residual by the same algorithm. The reciprocal normalized coordinates for this triple satisfy $(706+12968/13)/(14764/13)=3/2$. [Full per-seed results](strong-3-2.json) · [Nonintegral control reconstruction](strong-control.json) · [Direct checks](audit.json)

## Proof and reconstruction

In general put $a/b=X+Y$ in lowest terms, $c=b(X-Y)=v/u$ in lowest terms with $0\le v<au$. Define
\[
 F(v,u)=(a^2u^2+v^2)(a^4u^4+14a^2u^2v^2+v^4)+32b^6u^6.
\]
Then $F(v,u)=32N(bWu)^6$. Write $32N=K g^6$ with $K$ sixth-power-free. Since $F$ is a positive integer, the rational number $gbWu$ has to be an integer $h$: at every prime a negative valuation of $h$ would make $v_p(Kh^6)<0$. Thus $F(v,u)=Kh^6$. For $p^e\parallel K$, primitivity forces $p\nmid u$, because $F(v,0)=v^6$. Consequently $v/u$ modulo $p^e$ must be a root of $F(x,1)$. Prime-field root completeness is independently checked by the degree of $\gcd(F(x,1),x^p-x)$, with polynomial exponentiation modulo $F$. Each root is lifted through the required prime power, including every branch at singular roots.

A missing root at one mandatory prime power eliminates 424 seeds. For the other 13, combining the roots gives 13,976 classes modulo $K$. Exact testing of 81,317 directions gives no solution. The individual denominator bounds from this first step range from 4,783,364,800,447 to 2,704,452,675,808,761. [All 437 first-stage outcomes](sum-3-2.json) · [Restoration code](recover.py)

For a supplementary prime power $q=p^e$, test the two primitive charts $(c:1)$ and $(1:t)$ with $p\mid t$. The sixth-power condition on an integer $F$ is exactly membership in $K\{z^6\bmod q\}$. If the second chart is impossible, every primitive solution has $u$ a unit at $p$ and its affine residue belongs to the complete enumerated list. Empty charts on both sides eliminate seven additional seeds. Otherwise the new affine list may enlarge one of the original prime powers or contribute a relatively prime factor to the CRT modulus. All choices and numbers of admitted residues are recorded. [Prime-power refinement](stronger.py)

For each combined root $r\bmod M$, one has $v\equiv ru\bmod M$. If $2vu<M$, the reduced fraction $((ru-v)/M)/u$ must be a continued-fraction convergent to $r/M$ by Legendre's theorem. It is reduced because $\gcd(u,M)=\gcd(u,v)=1$. The case $v=0$ is tested separately by the same recursion at $r=0$. Since $0\le v<au$, this recovers every allowed $u\le\lfloor\sqrt{(M-1)/(2a)}\rfloor$. Each reconstructed direction is accepted only if the integer $F(v,u)/K$ is an exact sixth power, followed by direct substitution into the original equation.

## Validation and scope

The verifier confirms all mandatory prime-field root lists at 1,152 distinct primes by independent Frobenius polynomial arithmetic. All first-stage exclusions with higher prime-power exponent were checked by a second brute-force calculation. It compares convergent retrieval with exhaustive enumeration in 3,569 small-modulus tests. Two planted rational examples recover their exact original coordinates; the older example has fixed sum $49/117$. This investigation ranges over every rational $c$ within its stated bound and imposes no fixed quadratic field. Counts for the two reconstruction stages are separate and overlap. [Verification program](audit.py) · [Both controls](controls.json)

The standalone verifier works directly with the ordered list of 437 integers, whose canonical SHA-256 digest is specified in its source. It verifies the primes used in exclusions with recursive Lucas certificates and independently evaluates the projective charts. Passing the Selmer directory also checks the six-way index and integer correspondence and the exceptional rank-zero supplement; the Selmer group's own verifier checks its arithmetic. The finite search bounds remain independent of those Selmer results.

~~~sh
python verify_local.py --selmer-dir ../r10-elliptic-selmer
python recover.py
python stronger.py
python audit.py
~~~
