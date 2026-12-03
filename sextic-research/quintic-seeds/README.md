# A quintic seed for a sixth-power equation

Consider positive rational numbers satisfying both equations

$$F^5=\sum_{i=1}^{4}A_i^5,\qquad F^6=\sum_{i=1}^{4}A_i^6+E^6.$$

Normalize the quintic seed to coprime positive integers. Then $E^6$ is an integer, so any rational $E$ is also an integer. Every such common solution satisfies **$84\mid E$** and **$F>7^6=117649$**. The divisibility requirements at 2, 3 and 7 are individually sharp over the corresponding local fields.

## Necessary conditions

Fix $p=2,3,7$. Sixth powers of units are 1 modulo $8,9,7$, respectively. Counting the five summands shows that $F$ is a unit and exactly one summand is a unit. A nonunit $F$ would force all five nonunits, contradicting the normalized seed. The unique unit must be among the four $A_i$, since otherwise the quintic equation would make $F$ a nonunit. Call it $U$, with the index allowed to depend on $p$. The other three quintic inputs and $E$ are all divisible by $p$. The map $x\mapsto x^5$ is injective modulo these three primes, so $F\equiv U\pmod p$. The quotient $(F^5-U^5)/(F-U)$ is $5U^4$ modulo $p$, a unit. In particular $p^5\mid F-U$.

At 2 write the other three inputs as $2x_i$, and $F=U+32h$. The quintic identity modulo 64 gives $h\equiv\sum_i x_i\pmod2$. The sixth identity modulo 128 gives

$$E^6\equiv 64\left(h-\sum_ix_i\right)\equiv0\pmod{128},$$

because $F^6-U^6\equiv 64h\pmod{128}$. Therefore $4\mid E$. Together with $3\mid E$ and $7\mid E$, this proves $84\mid E$.

At 3 write the other inputs as $3v_i$, $F=U+3^5 h$. Dividing the quintic difference by $3^5$ gives $5U^4h\equiv\sum v_i^5\pmod3$. Dividing the sixth difference by $3^6$ and substituting gives

$$(E/3)^6\equiv\sum_i(Uv_i-v_i^2)\equiv\#\{i:v_i\equiv-U\bmod3\}\pmod3.$$

The count cannot be two. A count of one gives $v_3(E)=1$, and counts zero and three force $9\mid E$.

At 7 let $t$ be the least valuation among the three nonunit quintic inputs, write them as $7^t v_i$, and let $s=\min(t,v_7(E))$. In $F^6-U^6$, divide the four sixth powers by $7^{6s}$. The result is the number of unit terms modulo 7, an integer from one through four, so its valuation is zero. The quotient $(F^6-U^6)/(F-U)$ is also a 7-unit. Consequently

$$v_7(F-U)=6s,\qquad v_7\left(\sum_i v_i^5\right)=6s-5t\in[0,t].$$

In particular $F-U$ is a positive multiple of $7^6$. If all three marked primes have the same exceptional input, $F-U$ is a multiple of $2^5\,3^5\,7^6=914838624$.

## Sharp local controls

Take $U=1$, the three remaining inputs $p(x,y,z)$, $F=1+p^5h$, and $c=v_p(6)$. Prescribe any $E\in4\mathbb Z_2$ for $p=2$ or $E\in p\mathbb Z_p$ for $p=3,7$. Subtract the two sides and divide by $p^5$ and $p^{5+c}$, respectively. The resulting polynomials reduce modulo $p$ to

$$5h-(x^5+y^5+z^5),\qquad \frac6{p^c}h-p^{1-c}(x^6+y^6+z^6)-\frac{E^6}{p^{5+c}}.$$

Once $x,y,z$ are chosen, set $5h=x^5+y^5+z^5\bmod p$. Choose $(x,y,z)=(1,1,1)$ at 2. At 3 take $(1,1,1)$ if $9\mid E$, or $(1,1,-1)$ otherwise. At 7 take $(1,1,3)$. Both reductions vanish, and the determinant of the Jacobian in $(h,x)$ equals $5(6/p^c)x^4\bmod p$, a unit. Multivariate Hensel lifting gives an actual $p$-adic solution, with all four quintic inputs nonzero. In particular $E=84$ attains the simultaneous valuation pattern $(2,1,1)$ in the three local controls. The [verifier](verify.py) checks nine such branches through precision $p^{30}$ and verifies both original equations at that precision.

## A formal branch for prescribed small-input ratios

Choose any three positive rational numbers $a,b,c$. Put $S=a^5+b^5+c^5$, $R=a^6+b^6+c^6$, and $u=5/(6S)$. Set $U=u$ and the three other inputs to $aT^6,bT^6,cT^6$. The quintic equation is solved exactly in $\mathbb Q[[T]]$ by

$$F=u\left(1+(S/u^5)T^{30}\right)^{1/5}.$$

The normalization gives $F^6-u^6=T^{30}+O(T^{60})$. Thus the sixth equation has the exact formal solution

$$E=T^5\left(\frac{F^6-u^6}{T^{30}}-RT^6\right)^{1/6}.$$

The series in parentheses has constant term 1. Both binomial series converge over the reals for sufficiently small positive $T$, producing positive coordinates. For each prime they also converge when $T$ is sufficiently small in that local field. For any prescribed finite set of primes, a nonzero rational $T$ can be chosen sufficiently small at all of them and at the real place. The resulting roots live in each completion. A rational specialization with both roots rational remains open. The verifier confirms the identities through degree 18 in $T^6$ after removing the respective leading powers, on three different shapes.

## Catalogued examples

The verified public table of sums of five signed fifth powers contains 5,531 rows in this snapshot, four with zero target. Two of those have a single positive term and four negative ones. Lander–Parkin's right-hand base 144 is even. Frye's right-hand base 85,359 has three odd inputs. The other two zero-target rows have a two-versus-three sign pattern. The [saved rows](catalogue-zeroes.csv) and [snapshot metadata](source-status.json) document the scope. OEIS identifies the same two positive primitive seeds, and a search of the cited tables found no published infinite family of inequivalent positive 4→1 seeds. [Lander–Parkin, 1966](https://doi.org/10.1090/S0002-9904-1966-11654-3) · [Verified table](https://powersums.jorisperrenet.com/5th-powers/5-5-n/) · [OEIS A134341](https://oeis.org/A134341)

Reproduce the local and formal checks with Python 3.

~~~sh
python3 verify.py > /tmp/sextic-quintic-check.json
cmp /tmp/sextic-quintic-check.json results.json
~~~
