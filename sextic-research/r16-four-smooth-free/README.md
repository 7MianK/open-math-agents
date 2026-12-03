# Four (2,3,7)-smooth summands and one unrestricted summand

We seek positive integers satisfying
$$F^6=X^6+a^6+b^6+c^6+d^6,$$
where only $a,b,c,d$ have prescribed prime support $\{2,3,7\}$. The search allows any prime factors in $X$, and repetitions among the five summands.

No positive solution occurred in the checked sets. In particular, **every possible unrestricted $X$ was excluded for all $F=13^e$ with $1\le e\le23$**, and thus whenever the largest divisor of $F$ coprime to 42 is one of these 23 powers.

## Two congruences valid at all heights

* $13\mid F$ if and only if $13\mid X$. The four smooth sixth powers are each $\pm1$ modulo 13. Their possible even sums are $-4,-2,0,2,4$, while $F^6-X^6$ equals $\pm1$ if precisely one of $F,X$ vanishes modulo 13. If both vanish the four signs must be two positive and two negative.
* $19\nmid F$. The four smooth residues belong to $H=\{1,7,11\}$. Neither a sum of four nor a sum of five members of $H$ can vanish modulo 19, as enumeration of the 15 and 21 multisets shows. If $19\mid X$, the four residues must be $r,r,7r,11r$, with $r=F^6\bmod19$.

In a primitive solution each of $2,3,7$ divides precisely four of all five left bases, by counting unit sixth powers modulo 8, 9 and 7. The right-hand base is coprime to 42. Any common divisor of all six bases is smooth, so normalizing removes the entire $(2,3,7)$-smooth part from $F$. A complete exclusion for a primitive right-hand base also excludes all its $(2,3,7)$-smooth multiples, including nonprimitive solutions.

## Checking a prescribed difference

For a prescribed $T=F^6-X^6>0$, the program recovers all representations as a sum of four positive smooth sixth powers. More generally consider a remaining sum $T$ of $k=2,3,4$ powers. For $p=2,3,7$, the minimum valuation of a summand base is $h_p=\lfloor v_p(T)/6\rfloor$, because after its removal the number of units is 1 to $k$ and gives the sum modulo 8, 9 and 7 respectively. Removing the common base factor $g=\prod p^{h_p}$ gives an integral target $T'=T/g^6$. Its residues modulo 8, 9 and 7 must be the exact unit counts $c_p$, respectively. The common scaling does not affect these counts because other prime factors contribute unit sixth powers.

If $c_p=1$, enumerate the possible $p$-unit base using $z^6\equiv T'\pmod{p^6}$. If every $c_p\ge2$ and $k=3,4$, the total number of distinct-prime incidences is $\sum_p(k-c_p)\le3(k-2)<2k$. At least one of the $k$ bases is therefore 1 or a pure power of 2, 3, or 7. If the incidence count is below $k$, at least one base equals 1. Trying the indicated entries and recursing enumerates every representation. At length two, divide by the exact common factor and look up the sum for all pairs having disjoint prime supports. Every hit is checked in the original integer equation. [Four-term search](four.py) · [Underlying smooth-pair table](../r16-smooth-targets/search.py)

For a fixed primitive $F$ and a range of unrestricted $X$, one can avoid testing every integer individually. Let $M$ be the subset of $2,3,7$ where $X$ is a unit. For each $p\in M$, $X\equiv F\zeta\pmod{p^6}$ for one of the sixth roots of unity $\zeta$. For each other $p$, one smooth base must supply its sole unit, and all smooth bases are nonunits at all primes of $M$. Smooth candidates are enumerated by their exact prime masks. Those among them supplying unit roles have disjoint masks covering the complement of $M$. The verifier then enumerates the Chinese-remainder classes of $X$ for all feasible $M$ and recovers the four missing powers. All discarded progressions are excluded by necessary conditions only. [Driver](scan.py)

* Every $F$ in the 101-integer interval $99,999,913\le F\le100,000,013$, with **all** integers $1\le X<F$. The interval contains 10,099,996,162 pairs before primitive normalization. [Result](full-all-100M.txt)
* Each prime power $F=p^e$ in $10^{25}\le F\le10^{60}$ with $5\le p\le1500$, $p\ne7$. The 3,225 right-hand bases were tested with every $1\le F-X\le100,000$ (322,500,000 positions) and every $\lfloor F/2\rfloor\le X<\lfloor F/2\rfloor+10,000$ (32,250,000 positions). [Near-diagonal result](high-near-100000.txt) · [Middle range](high-middle-10000.txt)
* The independent direct scan in $X$ covers **every** $1\le X<F$ at $F=13^e$, $1\le e\le12$. These give 25,239,592,216,008 positions prior to congruence sieving. [Direct result](complete-powers13.txt)

## Reverse search over the four smooth bases

At $F=13^e$ with $e\ge2$, necessarily $X=13Y$. Put $H=13^6$ and $L=13^7$. Among the smooth bases exactly two have sixth power $1\pmod{13}$ and two have sixth power $-1\pmod{13}$. Enumerate the two pairs internally in increasing index order. Bucket every compatible negative pair by its sixth-power sum modulo $L$. For each positive pair with sum $s$, the required negative bucket residue must be one of $-s, H-s,-H-s$ modulo $L$ because $X^6/H=Y^6\equiv0,1,-1\pmod{13}$. The later square, cube and sixth-power congruences are direct residue tables, followed if needed by exact GMP integer sixth-root extraction. The finite search omits any smooth base that supplies a unit at $p\in\{2,3,7\}$ while failing the necessary congruence to $F^6$ modulo $p^6$. Two bases cannot both supply a unit at the same prime. This exhausts the finite quadruples and places no search bound on $X$ except positivity and $X<F$. [Independent GMP checker](reverse13.cpp)

For $F=13^{23}=41,753,905,413,413,116,367,045,797$ this leaves 10,541 positive-sign and 10,532 negative-sign candidate bases, 55,465,319 admissible negative pairs, and 1,914,255,622 compatible quadruples before the auxiliary residue tests. Every candidate fails those tests. Consequently this entire high right-hand base, including every possible unrestricted $1\le X<F$, has been excluded. [Full high-target output](reverse13-23.txt) · [Exponents 13–16](reverse13-through16.txt) · [Exponents 17–22](reverse13-through22.txt) · [Independent overlap at exponent 12](reverse13-12.txt)

## Positive controls and reproduction

A direct enumeration of all ordered-by-size four-tuples of smooth bases with sixth-power sum at most $100^6$ yields 37,516 distinct targets. The recovery program returns exactly all contributing quadruples for every one. Eight additional examples plant a positive $X$ containing a factor 11 and exercise all eight possible unit masks of $X$. Their constructed targets are congruent to the reference $F^6$ modulo $42^6$, and all planted solutions are recovered through the complete search path. [Oracle output](oracle.txt) · [Path audit](audit.py) · [Output](path-audit.txt)

The independent mod-$13^7$ search also recovers a planted value $X=169$ and the four smooth bases $42,15876,6804,56010528$ with their exact positive sixth-power sum. The GMP sixth-root test passed for this representation. The planted targets here are arbitrary positive sums rather than solutions of the open five-versus-one problem. [Control output](reverse13-plant-recovery.txt)

Run with Python 3, SymPy and GMP's C++ library. Keep the sibling smooth-targets directory available for the pair table.

```bash
python four.py
python audit.py
python scan.py full100000013
python scan.py near100000
python scan.py middle10000
python powers13.py 12
g++ -std=c++17 -O3 reverse13.cpp -lgmpxx -lgmp -o /tmp/reverse13
/tmp/reverse13 7 planted 30875784435579178186815789498562814352875785201
/tmp/reverse13 23
```
