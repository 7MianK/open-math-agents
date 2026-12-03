# Two residuals excluded for every rational denominator

For each of the two positive, squarefree integers in the table below, the equation
$u^6+v^6=R$ has no solution in rational numbers. This settles precisely these residuals.

Write $u=U/T$, $v=V/T$ with integers having $\gcd(U,V,T)=1$. If a prime divided both $U$ and $V$, the equality $U^6+V^6=RT^6$ and squarefreeness of $R$ would force it to divide $T$. Thus $U,V$ are coprime. The Gaussian integer $\alpha=U^3+iV^3$ has norm $RT^6$. Any Gaussian prime dividing both $\alpha$ and its conjugate divides $2U^3$ and $2V^3$. Coprimality therefore leaves only the prime over 2. If $U,V$ are both odd the norm has 2-adic valuation exactly one, and if they have opposite parity the norm is odd.

Use unique factorization in the Gaussian integers. For every odd prime $p$ dividing $R$, the table specifies a factor $a+bi$ with $a^2+b^2=p$. Exactly one of $a\pm bi$ divides $\alpha$, and its exponent is $1\pmod 6$. For any odd prime outside $R$, all exponents in $\alpha$ are multiples of six, since conjugate factors cannot both divide it. If $2$ divides $R$, the exponent of $1+i$ is exactly one. This gives $\alpha=\epsilon\delta\gamma^6$, with a Gaussian unit $\epsilon$ and with $\delta$ a product of one of each tabulated conjugate pair. The redundant conjugate choice for $1+i$ is harmless. If $3$ divided $\gamma$ in the Gaussian integers, it would divide both coordinates of $\alpha$, contrary to the coprimality of $U,V$.

Modulo 9, all Gaussian sixth powers of inputs for which the two coordinates are not both divisible by 3 lie in $\{1,-1,i,-i\}$. This is a table of 72 inputs. Ordinary integer cubes modulo 9 are $0,1,8$. Multiplication by a Gaussian unit only swaps coordinates and changes their signs, so both coordinates of $\delta$ must themselves lie in $\{0,1,8\}$ modulo 9. Every candidate in the following table fails.

| $R$ | Gaussian prime factors, up to conjugation | Residue pairs for $\delta$ modulo 9 |
|---|---|---|
| 4303542985628596875601011963477989089346 | $(1,1)$ and $(44122905903463541628,14315748930754568983)$ | $(5,2),(7,4),(7,5),(5,7)$ |
| 33401102435885368531191084049964231926544809 | $(36,19)$ and $(131152934708720332176,54373551623327502919)$ | $(8,6),(1,6),(1,3),(8,3)$ |

Run `python3 certificate.py` from any directory. The verifier uses Python's standard library. It checks every Gaussian residue, the norm factorizations, and recursive primality certificates verifying that each norm is prime. These certificates use an element of order $p-1$ modulo $p$ and certified complete factorizations of $p-1$. The elementary argument and verifier do not rely on any elliptic-rank calculation.
