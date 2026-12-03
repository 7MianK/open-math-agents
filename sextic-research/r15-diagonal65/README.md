# Two independent pairs in ratio two

Suppose positive integers satisfy
$$
F^6=U^6+A^6+(2A)^6+V^6+(2V)^6.
$$
Then both $F/\gcd(F,A)$ and $F/\gcd(F,V)$ exceed 10,000. Divide all six bases by $\gcd(F,A)$. From now on $F,A$ are coprime positive integers and $U,V$ may have arbitrary rational denominators. The remaining equation is $U^6+65V^6=D$, where $D=F^6-65A^6>0$. The same bound applies to $V$ by symmetry.

| Upper bound for normalized $F$ | Endpoint pairs | Small congruences | Bad-prime tests | Quadratic descent | Pure-cubic descent |
|---:|---:|---:|---:|---:|---:|
| 3,000 | 28,326 | 6,660 | 2,311 | 108 | 0 |
| 10,000 | 315,659 | 75,804 | 25,139 | 1,196 | 0 |

## Normalization and local tests

At each of $2,3,7$ a primitive local pair $u,v$ has $v_p(u^6+65v^6)<6$. If both are units the sum is 2 modulo 8, 3 modulo 9 or 3 modulo 7. If exactly one is a unit the sum is a unit. Thus $U,V$ are integral at these primes. The sixth powers modulo 8, 9 and 7 are zero or one. Coprimality of $F,A$ forces $F$ to be a unit at each place, and exactly one of the five summands is a unit. The pair $A,2A$ would contribute two units at 3 or 7 unless $21\mid A$. The program iterates every $F$ coprime to 42 and every positive multiple $A$ of 21 coprime to $F$ with $65A^6<F^6$.

At $p=5,13$ a primitive pair has norm valuation at most one since $v_p(65)=1$. At the other test primes where $-65$ is not a sixth power modulo $p$ the valuation is zero. Consequently $U,V$ are integral at every tested place. The generator enumerates possible residues of $D$, then writes $D=N h^6$ with $N$ sixth-power-free. A rational solution gives a primitive integer triple $u^6+65v^6=N t^6$. Since $v_p(N)<6$ we have $\gcd(u,v)=1$. Each $p\mid N$ leaves $v$ a unit. For $p\nmid260$ this gives a sixth root of $-65$ modulo $p$. For $p\mid260$ a nonzero exponent of $p$ in $N$ must be one. All prime factors were certified in PARI.

## Quadratic field

Set $w^2=-65$ and $\alpha=u^3+w v^3$. The maximal order is $\mathbf Z[w]$, the units are $\{\pm1\}$ and the class group is $C_4\times C_2$. The PARI program calls the unconditional class group certification. For each rational prime dividing the norm, $v$ is a unit and $w\equiv-u^3/v^3$ selects a unique prime ideal of degree one, including at ramified primes. Let $I$ be the product of the selected primes above $N$ with the exponents in $N$. Then $(\alpha)=I J^6$. For every split orientation choose a generator $\gamma=a+bw$ for $I^4$. Since the class group has no 3-torsion,
$$
\alpha=\gamma z^3,\qquad N\operatorname{Norm}(z)=t^2
$$
for some $z$ in this field. Indeed the ideal of $\alpha/\gamma$ is the cube of $J^2/I$, each unit is a cube and $\operatorname{Norm}(\gamma)=N^4$.

At a split $p\mid N$, the reductions of $\alpha,\gamma$ vanish in the selected component and are units in the other. Their ratio in the unit component is a cube, hence $a$ and $b$ must each be cubes modulo $p$. At an auxiliary prime $p\nmid N$, $z$ is integral and primitive in the power basis. Enumerate both projective charts for $z$ modulo $p^e$, requiring cube coordinates of $\gamma z^3$ and a square $N\operatorname{Norm}(z)$. Scaling by a rational unit preserves those requirements. The [independent replay](audit.py) works in the source charts $(u:v)$ instead. It checks the equation with an arbitrary $t$ modulo $p^e$ and enumerates every ring cube for $\alpha/\gamma$. It also verifies the norm and distinct orientations of every stored $\gamma$, and recovers the actual orientation of four planted rational points of denominator 11, including examples ramified at 2, 5 and 13.

## Reproduce

In a writable checkout, set GP to the PARI/GP executable. Python needs SymPy.

~~~sh
GP=gp
python3 seeds.py 10000 "$GP"
python3 build.py 10000 "$GP"
python3 sieve.py 10000
python3 audit.py 10000 "$GP"
~~~

The generated file live-10000.jsonl is the input to the pure-cubic certificate. The method puts no bound on $t$.

[Pure-cubic proof and full independent verifier for the 1,196 cases](../pure-cubic/batch10000/certificate/README.md) · [Quadratic orientation audit](audit-10000.txt) · [Quadratic survivors](live-10000.jsonl)
