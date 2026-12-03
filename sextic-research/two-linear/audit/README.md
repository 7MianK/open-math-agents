# Independent review of the two-term linear split

For positive coprime integers \(A,B\) with \(F=A+B\le5,000,000\), set \(R=F^6-A^6-B^6\) and \(N=R/42^6\). The independently reconstructed list of 437 rows agrees in every coordinate with `five-million.json`. These are the primitive splits for which \(N=x^6+y^6+z^6\) has solutions over every completion of the rationals. For each row no positive **integer** triple solves this last equation. The denominator-one search alone leaves possible triples with other rational denominators unresolved.

## Local solubility and necessary base divisibility

For \(p=2,3,7\), the nonzero unit sixth powers all reduce to 1 modulo 8, 9, 7 respectively. A p-adic pole in any of the three residual bases would, after clearing its maximal denominator, give a sum of one, two or three unit residues equal to zero. Hence the residual bases are integral at each of these primes. Since \(A,B\) are coprime, at least one is a unit, and comparison of the five summands with \(F^6\) forces exactly one unit in all. Thus \(p\nmid F\), exactly one of \(A,B\) is divisible by \(p\), and all three residual bases are divisible by \(p\). This proves \(42^6\mid R\).

If \(p^e\) exactly divides \(A\), with \(e>0\), then the binomial expansion gives \(v_7(R)=e\) for \(p=7\), and \(v_3(R)=e+1\) for \(p=3\). In each case \(6AB^5\) has strictly smaller valuation than all later terms. For 7, a primitive sum of three sixth powers is nonzero modulo 7, so \(v_7(N)\) is divisible by six. Therefore the 7-divisible base must have exponent at least 6 and divisible by 6. The 3-divisible base must have exponent at least 5. They are distinct below \(3^5 7^6\), which exceeds the audited bound. This justifies the orientation in `regions.py`.

To classify the ternary equation locally, scale the three variables by a common power of \(p\) until a coordinate is a unit. For \(p=2,3\), the primitive sums are precisely \(1,2,3\) modulo 8 or 9, respectively. Every unit congruent to 1 modulo 8 is a sixth power in \(\mathbf Q_2\), and every unit congruent to 1 modulo 9 is a sixth power in \(\mathbf Q_3\). Thus every target in one of those three residue classes is attained: fix zero, one, or two of the other coordinates to 1, choosing the remaining constants zero, then take the sixth root of a unit in class 1. This reproduces the stated tests on valuation and unit part after restoring the scale.

For \(p\ge5\) any primitive mod-\(p\) solution has a unit coordinate, so the corresponding derivative \(6x^5\) is nonzero modulo \(p\). Hensel's lemma lifts it to any integral target reducing to the same residue. A nonzero ternary zero modulo \(p\) consequently implies solubility for **every** \(N\in\mathbf Q_p\): multiply \(N\) by a sufficiently large sixth power of \(p\) so it reduces to zero, lift, then divide all three coordinates by the scaling power. When there is no nonzero ternary zero, the minimum coordinate valuation forces \(v_p(N)\equiv0\bmod6\), and the unit part must and can be represented modulo \(p\). The separate primitive-residue enumeration through 400 gives exactly the anisotropic primes 7, 31, 67, 79, 139 and 223. Above 400, the smooth projective plane sextic \(X^6+Y^6+Z^6=0\) has genus 10 and at least \(p+1-20\sqrt p>0\) points by Hasse–Weil. Every projective point gives a primitive zero for the lifting argument. Real solubility follows from \(N>0\).

## Independent arithmetic checks

The generator replay omits the preliminary 7-adic exponent and parity filters. It finds 13,069 cases with integral residual before exact local tests, then returns exactly the original list. The original-stage counts of 99,572 primitive candidates, 11,253 integral residuals and 746 passing 2/3/7 also agree. [Independent enumeration](local.py) · [Output](local.txt)

For the integer search take \(1\le x\le y\le z\). The largest variable satisfies \(3z^6\ge N\) and \(z^6<N\), and with \(t=N-z^6\), the middle variable satisfies \(2y^6\ge t\), \(y^6<t\), and \(y\le z\). For each modulus the independent verifier tests whether the remaining residue belongs to the complete sumset of the needed one or two sixth powers, then intersects the corresponding residue windows. A genuine triple meets every test. Exact binary search of the ordered table of sixth powers resolves any surviving last remainder. It returns 81,580 admissible largest bases, zero middle-base candidates, and zero witnesses across all 437 rows. All 40 planted triples were recovered by the independent C++ search; 20 separately tested triples were recovered by the original Python code, including repeated bases and a largest base of 118,235. [C++ verifier](exact.cpp) · [Inputs and positive controls](inputs.py) · [Output](exact.txt) · [Original implementation controls](original-plants.py)

```sh
python3 local.py
c++ -O3 -std=c++20 exact.cpp -o audit-exact
python3 inputs.py | ./audit-exact
python3 original-plants.py
```
