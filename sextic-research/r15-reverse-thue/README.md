# One repeated or fixed-ratio pair forces a large third group

If positive integers satisfy
$$F^6=A^6+(kA)^6+u^6+v^6+w^6,\qquad k\in\{1,2,4\},$$
then **$\max(u,v,w)>100000$**. This conclusion places no bound on $F$ or $A$. The three other bases can be equal, share factors, or bear any rational ratios to one another.

Put $q=1+k^6$, $H=100000$ and $0<N=F^6-qA^6\le3H^6$. A Padé approximation to a cubic root gives an explicit upper bound on all $A$, effective even for $q=2$. Continued fractions then reduce the possible endpoints to a triangle of moderate height and a few isolated convergents and their multiples. Each eligible residual above the previously verified unrestricted prefix was checked for all three positive sixth powers. [Uniform bound and proof](pade.md) · [Continued-fraction certificate](uniform-100000.json) · [Previous complete prefix to 1,250,000](../r14-unrestricted/summary-1250000.json)

| $k$ | $q$ | Cutoff $A_0$ for nonconvergents | Common continued-fraction terms checked | Eligible endpoint pairs above the prefix | Largest eligible $F$ | Triple hits |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 2 | 27,370,669 | 3,775 | 321 | 4,772,987 | 0 |
| 2 | 65 | 13,252,863 | 3,733 | 349 | 5,526,805 | 0 |
| 4 | 4097 | 5,589,885 | 4,287 | 187 | 4,743,841 | 0 |

## Exact recovery of the three free coordinates

Any counterexample can be divided by the gcd of all its bases to obtain a primitive one with the same pair ratio and with the three free bases no larger. In a primitive five-term solution $F$ is coprime to 42: otherwise all five terms must vanish modulo $2,3$ or $7$ since sixth powers are $0,1$ modulo $8,9,7$ and five is less than each modulus. For the same reason exactly one summand is a unit at each prime. The pair $A,kA$ contributes two units at 3 or 7 if $A$ is a unit there. Thus $21\mid A$, strengthened to $42\mid A$ when $k=1$.

For $A\le A_0$ the programs compute every integer $F>1250000$ such that $0<F^6-qA^6\le3H^6$. In the C++ program the floating estimate of the lower root is adjusted in both directions and certified by integer sixth powers. The independent Python program begins instead with the exact rational lower estimate $\lfloor10^{18}q^{1/6}\rfloor/10^{18}$. Above $A_0$ the programs add all possible scales of the upper convergents from the uniform proof. [Integer endpoint and triple search](window.cpp) · [Independent integer audit](audit.py)

For the original specialized equation, exactly one of $u,v,w$ is a 7-adic unit. Denote it by $u$. Since $7\mid A$, it satisfies $u^6\equiv F^6\bmod7^6$. The C++ program also uses the unique units at 2 and 3 to restrict the other entries. The independent Python audit uses only the 7-adic condition when recovering the triples: it enumerates every admissible $u$, then searches $(N-u^6)/7^6$ for a sum of two positive integer sixth powers with bases at most $\lfloor H/7\rfloor$. The two programs agree for every endpoint count. The audit performed 53,033,452 exact pair-sum lookups. [Audit totals](audit.json)

## Direct Thue cross-check and controls

For $H=100$ we also enumerated all 171,700 sorted triples for each $q$, screened exact local residues, and used the certified PARI/GP solver with flag 1 on the surviving cubic Thue equations $X^3-qY^3=N$. A sixth-power solution would require $X=F^2$ and $Y=A^2$ both to be positive squares. For $q=2,65,4097$ the numbers of complete Thue calls were 19, 5 and 2, respectively. They produced 5, 1 and 1 integer solutions, none of the required positive-square form. [Triple generator](filter.cpp) · [Direct solver](solve.py)

Each of the three cubic Thue solvers recovered a planted pair of positive squares. A separate large-endpoint test recovers $F=1,800,153$ and $A=1,600,136$ for $q=2$ with target $458025523538831188707615457201231057$. For $p=200017$, 2 is not a cube modulo $p$, so $p\mid X^3-2Y^3$ forces $p\mid X,Y$. The planted target has valuation six, forcing $p^2\mid X,Y$; a complete cubic Thue solve for $N/p^6=7153$ then recovers the two unrestricted integer coordinates. These tests plant targets of the binary difference. An independent positive triple $(43,42,84)$ exercises the subsequent three-term recovery. [Thue controls](thue-controls.jsonl) · [Large-endpoint control](large-control.jsonl) · [Exact Padé checks through order 40](pade-check.json)

Rebuild the uniform certificate, the search above the earlier prefix, and the independent audit with Python 3, a C++17 compiler and GMP. The direct Thue controls additionally use PARI/GP.

~~~sh
python reproduce.py
python pade_check.py
gp -fq controls.gp
gp -fq large-control.gp
~~~

[Independent exact verification of the continued-fraction intervals](../r15-reverse-thue-audit/README.md)
