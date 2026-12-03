# Four quartic inputs and the subset consequence

**Theorem.** Suppose positive rational numbers satisfy $a^4+b^4+c^4+d^4=f^4$. The positive number $K=f^6-a^6-b^6-c^6-d^6$ cannot be a rational square. In particular it cannot supply a fifth rational sixth power.

**Proof.** Clear denominators and divide by the common gcd. These operations scale $K$ by a rational sixth power and preserve whether it is a rational square. Modulo 16, fourth powers are 0 and 1. Primitivity thus forces $f$ odd, one odd input $u$, and three even inputs $V_1,V_2,V_3$. All inputs are smaller than $f$, so $\sum a_i^6<f^2\sum a_i^4=f^6$.

Put $g=\gcd(V_1,V_2,V_3)$ and $v_i=V_i/g$. Then $g$ is even and at least one $v_i$ is odd. Let $r$ count the odd $v_i$. Just as in the [three-input proof](README.md), factor the difference $f^6-u^6$ to obtain

$$S=\frac{(f^2+u^2)K}{g^4}
=(f^4+f^2u^2+u^4)\sum_{i=1}^3 v_i^4-g^2(f^2+u^2)\sum_{i=1}^3 v_i^6.$$

This expression is an integer. Its final term is divisible by 8, the first factor is 3 modulo 8, and $\sum v_i^4\equiv r\pmod8$. Thus $S\bmod 8\in\{3,6,1\}$.

If $K$ were a rational square, write $S=(f^2+u^2)(M/N)^2$ with $M/N$ reduced. The integer $f^2+u^2$ is 2 modulo 8. An even $N$ would make $M$ odd and force $SN^2=(f^2+u^2)M^2$ to be simultaneously 0 and 2 modulo 4. Therefore $N$ is odd, so $S\equiv2M^2\pmod8$ belongs to $\{0,2\}$. The two residue sets are disjoint.

## No subset has fourth-power sum equal to the same target

Suppose $a_1^6+\cdots+a_5^6=f^6$ with all variables positive rationals. For every subset $I\subseteq\{1,2,3,4,5\}$ one has

$$\sum_{i\in I}a_i^4\ne f^4.$$

The empty and one-element cases follow from $0<a_i<f$. Two positive rational fourth powers cannot sum to a fourth power, by Fermat's theorem for exponent four. For three terms the [three-input theorem](README.md) excludes a remaining sum of two sixth powers. For four terms the theorem above excludes a remaining sixth power. For five terms, $a_i^4>a_i^6/f^2$ for each $i$, so $\sum a_i^4>f^4$.

For the two-element case there is also a direct local proof under the five-term hypothesis. Normalize the two-term quartic identity $u^4+V^4=f^4$ exactly as above, with $u,f$ odd and $V$ even. With $g=V$ the same formula gives $S=(f^2+u^2)K/V^4\equiv3\pmod8$. It follows that $K$ has odd 2-adic valuation and that its odd unit is 3 modulo 4. Indeed $v_2(K)=4v_2(V)-1$ and $(f^2+u^2)/2\equiv1\pmod4$. On the other hand, $K$ would be the sum of three positive rational sixth powers. Remove a common power of 2 from their bases so that all three have odd denominators and at least one has odd numerator. Their sixth-power sum modulo 8 equals the number of odd numerators. Its 2-adic valuation is odd precisely when there are two, in which case the sum is 2 modulo 8 and its odd unit is 1 modulo 4. Factoring out a sixth power of 2 preserves both comparisons. This contradicts the quartic identity.

## Numerical audit

The [catalogue snapshot](four-catalogue.csv) contains 335 distinct primitive quartic identities. The verifier checks every identity, its positive residual, and the exact value of $S$. The residues 1, 3, and 6 modulo 8 occur 12, 21, and 302 times, respectively. The separate example $353^4=30^4+120^4+272^4+315^4$ gives $S\equiv3\pmod8$. The script separately tests all normalized residue patterns and 2,543 positive examples where $(f^2+u^2)(M/N)^2$ is an integer. [Catalogue](https://powersums.jorisperrenet.com/export.csv?category=4-1-4&sort=highest) · [Historical example](https://www.renyi.hu/~p_erdos/1983-27.pdf) · [Recorded checks](four-results.json)

Run the check offline with Python 3.

~~~sh
python3 four.py > /tmp/sextic-four-quartic.json
cmp /tmp/sextic-four-quartic.json four-results.json
~~~

The [Lean theorem for every sublist](Formal/NoQuarticSubset.lean) covers the full statement for the five positive integer bases, allowing repetitions. [Compilation instructions](Formal/README.md) reproduce the check.
