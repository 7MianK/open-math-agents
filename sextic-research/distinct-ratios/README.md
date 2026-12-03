# An all-scale exclusion for three distinct exceptional summands

Suppose five positive integer sixth powers sum to a sixth power with base $f$. Divide out the common gcd. For each $p=2,3,7$, exactly one summand base is a unit modulo $p$, and $f$ is also a unit. Indeed, the number of unit summands is congruent to 0 or 1 modulo 8, 9 and 7 respectively. A count of zero contradicts primitivity. For each of these primes the exceptional summand agrees in sixth power with $f$ modulo $p^6$.

Consider the case where the three exceptional summands are distinct. Write their ratios to $f$ in lowest terms as $a_p/b_p$, with $0<a_p<b_p$. Then $\gcd(b_p,42)=1$, $\gcd(a_p,42)=42/p$, and $a_p^6\equiv b_p^6\pmod{p^6}$.

**There is no solution with $b_2\le250$, $b_3\le800$, and $b_7\le15000$.** The right-hand base and the common denominator of the two remaining ratios are unrestricted. Each witness with distinct exceptional summands must exceed at least one of these three bounds.

## Reducing a triple to two sixth powers

There are 26, 61 and 171 possible fractions respectively. For each triple set $L=\operatorname{lcm}(b_2,b_3,b_7)$, $A_p=La_p/b_p$, and $R=(L^6-\sum A_p^6)/42^6$. The numerator is divisible by $42^6$ by the three exceptional congruences. The two remaining bases, each divisible by 42, would give two positive rational sixth powers adding to $R$. Conversely such a representation can be cleared of denominators to recover an integer identity.

| Stage | Number of triples remaining |
|---|---:|
| All three fractions chosen | 271,206 |
| Positive residual $R$ | 256,911 |
| Residues of a sum of two sixth powers at 2 and primes congruent to 3 modulo 4 | 391 |
| Valuation tests at small primes congruent to 3 modulo 4 | 206 |
| Complete factorization and valuation tests | 75 |
| Local tests of the two coprime factors below | 61 |
| Square quartic and quadratic character tests | 2 |
| Gaussian sixth-power character tests | 0 |

If $R=X^6+Y^6$ with $X,Y$ rational, a primitive common denominator cannot contain 2 or a prime $p\equiv3\pmod4$. At an odd such prime, a primitive pair of integral numerators has a unit sum of sixth powers. At 2 a primitive pair has sum of valuation zero or one. Consequently residue tests for integral bases at these primes are necessary, and $v_p(R)$ is a multiple of six for odd $p\equiv3\pmod4$.

Divide both integer numerators by their gcd to obtain primitive positive integers $u,v$. The prime exponents of $u^6+v^6$ agree with those of $R$ modulo six. Factor the sum into
$$U=u^2+v^2,\qquad V=u^4-u^2v^2+v^4.$$
These factors are coprime. A common divisor would divide $3u^2v^2$, and $U$ is coprime to $uv$ and to 3. The factor $V$ is coprime to 6. For each prime dividing $V$, $u/v$ has multiplicative order 12 modulo that prime. Thus every prime dividing $V$ is 1 modulo 12. Each prime power in the sixth-power-free part of $R$ is allocated entirely to one of the two factors, yielding $U=B z^6$ and $V=C w^6$ for positive integers $z,w$.

The program tests these two equations simultaneously modulo prime powers. For $p\ge5$ dividing $B$, one must have $3C$ square modulo $p$. For $p\mid C$, the two possible values of $s=(u/v)^2$ satisfy $s^2-s+1=0$, and $(1+s)B$ must be a square modulo $p$. Both values give the same test since $s$ is itself a square.

If $C$ is a square, $V$ is a square. Putting $s=u/v$ and $h=\sqrt{V}/v^2$ gives a point $(s^2,sh)$ on $y^2=x^3-x^2+x$. Its rational points are the identity, $(0,0)$ and $(1,\pm1)$, so $u=v$ and $R/2$ must be a rational sixth power. The [elementary rank and torsion argument](audit/mathematics.md), [elliptic curve check](audit/curve.gp) and [independent sieve](audit/verify.py) cover this step.

The two remaining triples correspond to the fractions $(63/65,238/491,2850/7247)$ and $(21/181,154/575,2850/7247)$ respectively. A [Gaussian integer descent](gaussian/README.md) excludes them using finite-field certificates. A shorter [modulo 9 Gaussian certificate](gaussian-mod9/README.md) directly tests the two residuals. An independent [elliptic rank calculation](twists/README.md) also excludes both.

## Reproduction

Use Python 3, SymPy and PARI/GP. From this directory run the following. The factor table contains the complete factorization of all 206 residuals. The independent audit proves that each stored factor is prime, verifies each product, and recomputes the residue sieves from the original height bounds.

```sh
python3 search.py --out initial.json
python3 all_scales.py
python3 ramified.py
python3 audit/verify.py
gp -fq audit/curve.gp
python3 gaussian/verify.py
python3 gaussian-mod9/certificate.py
gp -fq -s 128M twists/ranks.gp
```

The independent audit reports two survivors before the last descent. The separate Gaussian verifier checks both. These computations concern the specified box of three fractions and leave the existence question open.
