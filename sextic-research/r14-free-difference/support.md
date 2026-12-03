# When a small set of cyclotomic factors carries the denominator

Let $U>V>0$, $d>0$, $\gcd(U,V,d)=1$, and suppose
$$U^6-V^6=d^6(a^6+b^6+c^6+e^6),\qquad 1\le a,b,c,e\le H.$$
The coordinates can have any repetitions or common factors. In particular, for each prime $p$ dividing $d$ one has $p\nmid UV$.

Write $M_-=U-V$, $M_+=U+V$, $Q_-=U^2-UV+V^2$, and $Q_+=U^2+UV+V^2$. Their product is $U^6-V^6$. At a prime $p\ge5$ dividing $d$, the reduction of $U/V$ has order $1,2,3$, or $6$. Those four orders are represented by disjoint simple root sets of the four cyclotomic factors (orders $1,2,3,6$ correspond respectively to $M_-,M_+,Q_+,Q_-$). Consequently exactly one factor is divisible by $p$ and receives all of $p^{6v_p(d)}$.

If $2\mid d$, both $U,V$ are odd. The two quadratic factors are odd, and one of $U\pm V$ has valuation exactly one. Assign $2$ to the other linear factor, which has valuation at least $6v_2(d)-1$. If $3\mid d$, exactly one $U\pm V$ is divisible by three. The corresponding cubic sum or difference has valuation $v_3(U\pm V)+1$ by lifting the exponent. Assign $3$ to this linear factor, whose valuation is at least $6v_3(d)-1$.

Let $\mathcal S$ be the factors that receive at least one prime of $d$, and let $D$ be the sum of their degrees in $U,V$. Then
$$d^6\mid \gcd(d,6)\prod_{P\in\mathcal S}P(U,V).$$
Regardless of congruences, $6(U-1)^5<U^6-(U-1)^6\le4H^6d^6$, so
$$U<1+(2/3)^{1/5}(Hd)^{6/5}.$$
The factors satisfy $M_-<U$, $M_+<2U$, $Q_-<U^2$, and $Q_+<3U^2$. Thus, for $D<5$, the two bounds imply $d=O(H^{D/(5-D)})$ with absolute constants. For one prime power one has $D\le2$, giving $d=O(H^{2/3})$. If the prime is $2,3$ or $5\bmod6$, one even has $D=1$.

For $D\le3$ the product is at most $6U^3$ (the largest constant needed for degree three is the product of one linear and one quadratic bound). For $H=1000$ put $B(d)=1+(2/3)^{1/5}(1000d)^{6/5}$. The ratio $d^6/B(d)^3$ increases strictly with $d$, since $d^2/B(d)$ does. Exact integer fifth-root comparisons give
$$100000^6>18 B(100000)^3,\qquad 130000^6>36 B(130000)^3.$$
When $6\nmid d$, the possible loss $\gcd(d,6)$ is at most three. Thus all $D\le3$ cases either have $d\le100000$ or $6\mid d$ and $100000<d\le130000$. Both finite sets were enumerated in full. [Threshold computation](support.py) · [Exact integer inequalities](support.json)

It follows that the corresponding exclusion has no denominator bound, including every prime power, every $d$ whose prime divisors all lie in $\{2,3\}\cup\{p:p\equiv5\bmod6\}$, and every $d$ supported on at most two primes unless they are assigned to the two different quadratic factors. In the exceptional two-prime case, both primes must be $1\bmod6$.

For a primitive solution of the original integer equation, choose any summand $V$ to set aside, and let $d$ be the gcd of the other four integer bases. A divisor $p\mid d$ cannot divide either $U$ or $V$, since the equation would then force both to vanish modulo $p$ and all six bases would have a common divisor. Dividing the other four bases by $d$ therefore places this primitive solution directly in the normalization above.
