# Five unpaired (2,3,7)-smooth sixth powers

With positive left-hand bases composed only of 2, 3 and 7, the equation
$$x_1^6+x_2^6+x_3^6+x_4^6+x_5^6=F^6$$
has no solution for $F\le10^9$, regardless of the factorization of $F$. Repeated bases are included. A separate high search covers every prime power $F=p^e$ between $10^{25}$ and $10^{60}$ with $p\le1500$, and also tests the nine short intervals specified below. None supplies a positive solution. Only the left-hand bases are restricted to be smooth.

## Necessary residue patterns

Divide out the common gcd of all six bases. At each $p=2,3,7$, at least one left-hand base is a unit. Unit sixth powers are 1 modulo 8, 9 and 7, respectively. A nonunit sixth power vanishes modulo the corresponding modulus. Since there are five summands, their unit count can equal a sixth power only when it is **one**. Therefore $F$ is a unit at 2, 3 and 7. For any solution with the same base providing several of these unit roles, this base appears just once in the unit group. At each $p$ the unique unit base $m_p$ must satisfy $m_p^6\equiv F^6\pmod{p^6}$. All these conditions use only elementary arithmetic.

All the bases also avoid 13 and 19. At 13 their sixth powers are $\pm1$ and there must be either two or three positive residues. In particular $13\nmid F$. If $x=2^a3^b7^c$, its sign here is $(-1)^{a+c}$. At 19 its sixth power is $7^{a+b}$ in the order-three group $\{1,7,11\}$. Among the 21 multisets of size five, exactly three have sum zero or a sixth-power residue. They consist of four copies of $r$ and one of $7r$, giving $F^6\equiv11r\pmod{19}$. Consequently $19\nmid F$ and $F$ selects the repeated residue uniquely. These are unbounded statements for the entire smooth family.

## Exact completion after choosing the unit bases

Enumerate in the order $p=7,3,2$ the bases that uniquely supply the unit at those primes. For each choice, record all primes among the three at which it is a unit. Reject overlaps between two distinct bases and require each chosen base to meet the $p^6$ condition for every unit role it holds. The remaining $k=2,3,4$ bases all have a factor 42. After division by $42^6$ their prescribed sixth-power sum is an exact positive integer $T$.

When $k>2$, the largest base $z$ satisfies $T/k\le z^6\le T-(k-1)$. Try every smooth base in this interval, recursively. When $k=2$, suppose $T=a^6+b^6$. For each $p\in\{2,3,7\}$,
$$
\min(v_p(a),v_p(b))=\lfloor v_p(T)/6\rfloor.
$$
Indeed after removing the common power the unit count is one or two and does not vanish modulo 8, 9, or 7. The residual valuation is zero except for two odd bases at 2, when it is one. This determines $g=\gcd(a,b)$ exactly because the bases are smooth. The reduced pair has disjoint prime supports. A table of all sums of two sixth powers of disjoint-support smooth bases now answers the exact integer membership question. On a hit, a base with support of size at most one always exists, so enumerating these bases recovers the pair. The code verifies each hit in the original equation.

For any solution, its common divisor equals the entire $(2,3,7)$-smooth part of $F$: no other prime divides all left bases, and the primitive right-hand base is coprime to 42. Thus the lower interval actually excludes all $F$ whose largest divisor coprime to 42 is at most $10^9$, with no bound on $F$ itself. The same lifting statement applies to each excluded high prime power. The high-band code strips these factors before testing and would rescale any genuine witness.

## Results

* All positive $F\le10^9$. The preliminary congruences leave 4,549,009 right-hand bases and 1,830,523 with a nonempty pool at each of the three unit primes. The search tests 6,971,159 two-term tails, 50,716 three-term tails and 17 four-term tails. There are no hits. [Full interval output](interval-1B.txt)
* All 3,225 prime-power targets $10^{25}\le p^e\le10^{60}$ with $5\le p\le1500$, $p\ne7$. The largest table contains 308,769 smooth bases and 2,958,683 different reduced two-term sums. The search tests 3,342,304 two-term tails and 38 three-term tails. There are no hits. The exponents of 2, 3 or 7 as the prime right-hand base are excluded in a primitive solution by the unit argument. [Prime-power output](high.log)
* All 1,001 right-hand bases $10^d\le F\le10^d+1000$ at each $d=25,30,35,40,45,50,55,59$, and the 1,001 bases $10^{60}-1000\le F\le10^{60}$. The 9,009 integers include 2,577 coprime to 42. After stripping the smooth part of each right-hand base, all 9,009 reduced targets are distinct. The search finds no solution after 11,484,640 two-term tails and 215 three-term tails. This covers nonprimitive inputs as well. [High-band output](all-bands.txt)

Three planted **positive sums** exercise distinct unit roles and leave respectively two, three and four terms for completion. Their targets are defined by summing the five positive sixth powers. A separate verifier enumerates every ordered-by-size smooth five-tuple whose sixth-power sum is at most $160^6$. It obtains 61 distinct targets satisfying the unit, 13 and 19 patterns. The search recovers exactly the complete list of five-tuples for each target. It also checks all eligible genuine sixth-power targets through 160. [Independent audit](audit.py) · [Output](audit.txt)

Reproduce with Python 3 and SymPy in this directory.

```bash
python audit.py
python interval.py 1000000000
python search.py --digits 60 --low 25 --prime 1500
python high_bands.py 1000
```

[Search and tail oracle](search.py) · [Full interval enumeration](interval.py) · [High intervals](high_bands.py)
