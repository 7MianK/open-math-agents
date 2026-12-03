# A simultaneous upper bound for three sixth-power differences

Let $q\in\{2,65,4097\}$, $\beta=q^{1/6}$, and $0<N=F^6-qA^6\le L$. The bound applies to every $N$ in this interval and all positive integers $A,F$, including noncoprime endpoints.

## Rational approximation of a cubic root

Put $a=1/3$. In each row $\xi=(1+\delta/M)^{1/3}=(b/c)\beta^2$.

| $q$ | $M$ | $\delta$ | $b$ | $c$ | $K$ | $Q$ | $E$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 125 | 3 | 4 | 5 | $7/4$ | 896 | 31 |
| 65 | 64 | 1 | 1 | 4 | $21/4$ | 1365 | 48 |
| 4097 | 4096 | 1 | 1 | 16 | $21/4$ | 86037 | 3120 |

Use generalized binomial coefficients to define
$$P_n(z)=\sum_{j=0}^n(-z)^j\binom{n+a}{j}\binom{2n-j}{n},\qquad
Q_n(z)=\sum_{j=0}^n(-z)^j\binom{n-a}{j}\binom{2n-j}{n}.$$
With $(v)_j$ denoting the rising factorial,
$$Q_n(z)(1-z)^a-P_n(z)
=-\frac{(1-a)_n(a)_{n+1}}{(2n+1)!}z^{2n+1}
\,{}_2F_1(n+1,n+1-a;2n+2;z).$$
Here the hypergeometric function takes value one at zero. For a coefficient proof, divide the coefficient of $z^\ell$ in $Q_n(z)(1-z)^a$ by $(-1)^\ell\binom a\ell\binom{2n}{n}$. The terminating Pfaff–Saalschütz sum gives
$$
{}_3F_2(-n,a-n,-\ell;-2n,1+a-\ell;1)
=\frac{(-n-a)_n(\ell-2n)_n}{(-2n)_n(\ell-n-a)_n}.
$$
For $\ell\le n$ this gives the coefficients of $P_n$. For $n<\ell\le2n$ it vanishes. At $\ell=2n+1$ it gives the leading remainder above and the ratio of consecutive remainder coefficients at $\ell=2n+1+j$ is $(n+1+j)(n+1-a+j)/[(2n+2+j)(j+1)]$. The case $n=0$ follows directly from the binomial series. [Terminating summation](https://dlmf.nist.gov/16.4#E3)

At $z=-\delta/M$ the hypergeometric factor is positive and at most one by the Euler beta integral. Its positive normalized weight is multiplied by $(1-zt)^{-n-1}\le1$ for $0\le t\le1$. Moreover
$$\frac{(1-a)_n(a)_{n+1}}{(2n+1)!}
=\frac{a\prod_{k=1}^n(k^2-a^2)}{(2n+1)!}
\le\frac a{(2n+1)\binom{2n}{n}}\le\frac a{4^n}.$$
The last bound follows by summing all $2n+1$ binomial coefficients. [Euler integral](https://dlmf.nist.gov/15.6#E1)

For $\delta=1$ put $D_n=3^{n+v_3(n!)}$. For $\delta=3$ put $D_n=3^{v_3(n!)}$. The values $p_n=D_nM^nP_n(-\delta/M)$ and $q_n=D_nM^nQ_n(-\delta/M)$ are positive integers. At primes other than three, the upper arguments of the generalized binomial coefficients are local integers. The binomial polynomial takes integer values on nonnegative integers and extends continuously to local integers. At three the denominator of $\binom{n\pm1/3}{j}$ has valuation $j+v_3(j!)$. The factor $\delta^j$ cancels the first $j$ powers of three when $\delta=3$. In the cases $\delta=1,3$ one has $D_n\le(3\sqrt3)^n$ and $D_n\le(\sqrt3)^n$, respectively, so $D_n\le K^n$.

Since $\binom{n-a}{j}\le\binom nj$ and $\binom{2n-j}{n}\le4^n$, the polynomial and remainder bounds give
$$0<q_n\le[4K(M+\delta)]^n\le Q^n,\qquad
|q_n\xi-p_n|\le\frac{a\delta}M\left(\frac{K\delta^2}{4M}\right)^n<E^{-n}.$$
The table uses $Q=4K(M+\delta)$ and $E=\lfloor4M/(K\delta^2)\rfloor$, and all rows satisfy the integer inequality $Q^{100}\le E^{199}$. Consecutive approximants are distinct. The polynomial $P_{n+1}Q_n-P_nQ_{n+1}$ has degree at most $2n+1$ and vanishing order exactly $2n+1$ at zero by the leading remainder. Therefore it does not vanish at $-\delta/M$.

## Finite denominator bound

Set $\kappa=199/100$. For integers $X,Y$ with $Y>0$, choose the smallest $n$ with $E^n>2Y$. One of $(p_n,q_n),(p_{n+1},q_{n+1})$ has nonzero determinant with $(X,Y)$. Calling its index $i$, use $Y|p_i-q_i\xi|<1/2$ to obtain
$$|\xi-X/Y|>\frac1{2Yq_i}\ge\frac1{2YQ^2(2Y)^\kappa}.$$
Here $q_i\le Q^{n+1}\le Q^2(2Y)^\kappa$ by minimality of $n$. The argument allows unreduced $X/Y$.

Take $X=bF^2$ and $Y=cA^2$. Since $F/A>\beta>1$,
$$0<X/Y-\xi=\frac bc\frac{N/A^6}{(F/A)^4+(F/A)^2\beta^2+\beta^4}<\frac{bN}{cA^6}.$$
Combining and using $(2c)^\kappa<(2c)^2$ gives
$$A^{4-2\kappa}<8bc^2NQ^2,\qquad A<(8bc^2LQ^2)^{50}.$$
This coarse bound selects a finite continued-fraction precision. [Exact constants and continued fractions](uniform.py)

## Ordinary range and convergents

For $N\le3H^6$, write $g=\gcd(F,A)$, $F=gf$, $A=gh$. If $f/h$ is not a continued-fraction convergent of $\beta$, Legendre's criterion gives $f/h-\beta\ge1/(2h^2)$. The mean value inequality gives
$$N\ge6(\beta A)^5(F-\beta A)\ge3\beta^5A^4g^2.$$
It follows that $A^{24}\le H^{36}/q^5$, so $A\le A_0=\lfloor(H^{36}/q^5)^{1/24}\rfloor$.

For convergents, use the bound $B=(8bc^2LQ^2)^{50}$ for $A$. Enclose $\beta$ between $s/2^k$ and $(s+1)/2^k$ with $s=\lfloor(q2^{6k})^{1/6}\rfloor$. At each Euclidean-division step the rational endpoints must have the same partial quotient. This certifies the continued-fraction prefix of $\beta$. The computation stops once the common convergent denominator exceeds $B$. For each upper convergent with $0<K'=f^6-qh^6\le3H^6$ include every scale $1\le g\le\lfloor(3H^6/K')^{1/6}\rfloor$. Together with $A\le A_0$ this covers all pairs $(F,A)$.
