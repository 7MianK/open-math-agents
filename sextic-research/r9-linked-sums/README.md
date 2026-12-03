# Independent rescaling of equal sums of three sixth powers

Consider an exact identity
\[
 f^6+a^6+b^6=c^6+d^6+e^6=S,
\]
with all bases positive. This construction chooses two independent positive rational scaling factors. A positive integer solution of
\[
 S U^6+D V^6=Z^6,\qquad D=a^6+b^6=S-f^6,
\]
would immediately give five positive bases \((cU,dU,eU,aV,bV)\) with right-hand base \(Z\). Homogeneity allows primitive positive integers \((U,V,Z)\) without restricting either rational scale.

**None of the 3,282 orientations of the 547 source identities admits a completion at any positive rational scales.** Two resulting sextics have points over every completion of \(\mathbf Q\) and no projective rational point. The last one comes from
\[
 4853^6+7929^6+11396^6=1505^6+10285^6+10404^6.
\]
This result controls the two linked scaling factors in the specified construction. The general five-to-one problem remains open.

The Power Sums catalogue supplies 546 distinct primitive identities, with three choices of distinguished summand on each side (3,276 orientations). The additional MathWorld identity is \(1^6+132^6+133^6=71^6+92^6+147^6\). Every input identity was checked in exact integers. [Frozen source CSV](source.csv) · [Power Sums source](https://powersums.jorisperrenet.com/export.csv?category=6-3-3&sort=highest) · [MathWorld supplement](https://mathworld.wolfram.com/DiophantineEquation6thPowers.html)

## All-height certificates

| Source | Orientations | Small prime obstruction | Binary valuation obstruction | Rank-zero obstruction | Real quadratic descent | Remaining |
|---|---:|---:|---:|---:|---:|---:|
| Power Sums catalogue | 3,276 | 3,271 | 4 | 0 | 1 | 0 |
| Additional MathWorld identity | 6 | 5 | 0 | 1 | 0 | 0 |

For a diagonal equation \(\sum_i a_iX_i^6=0\), write \(a_i=p^{e_i}u_i\) with \(u_i\) a unit. Select an index \(j\) of minimum term valuation. After dividing by this valuation and rescaling variables by powers of \(p\), the coefficients become \(p^{(e_i-e_j)\bmod6}u_i\) with the \(j\)-th variable a unit. Try each \(j\) and reduce modulo 8 at 2, modulo 9 at 3, or modulo \(p\) otherwise. Trying all unit sixth powers in the chosen coordinate and all sixth powers in the other two is necessary. It is sufficient locally as well: with unit \(j\), Hensel lifts at \(p\ge5\); at 2 and 3 the sixth-power units are exactly 1 modulo 8 and 9, respectively. Any coordinate vanishing in a residue test can be represented by a sufficiently small nonzero p-adic integer before solving in the unit coordinate. The independent verifier replays every reported local obstruction without fixing a unit coordinate to one. [Generator](linked.py) · [Per-orientation certificates](local-certificates.json) · [Independent verifier](verify.py)

There is also a certificate depending only on the common sum. Any linked completion must satisfy
\[
 Z^6+(fV)^6=S(U^6+V^6).
\]
For each prime \(p\equiv3\bmod4\), \(v_p(x^6+y^6)=6\min(v_p(x),v_p(y))\) for nonzero rationals, since \(-1\) is a nonsquare modulo \(p\). Hence \(v_p(S)\) must be divisible by 6. In the four additional exclusions, a prime dividing \(S\) to exponent exactly one is respectively 2399, 2556523, 3391 or 4240200919. Trial division verifies these four primes. More generally, among the 547 distinct common sums, exactly **466** have at least one prime of this type with valuation nonzero modulo six. For every such common sum, the larger equation \(X^6+Y^6=S(C^6+D^6)\) has no nonzero positive rational solution, even with all four variables independent. The count uses complete integer factorizations and recursive Lucas primality certificates (trial division for small factors). [Factorizations and certificates](common-factors.json) · [Independent verification](common.py)

The two remaining locally soluble curves have \(\gcd(S,D)=\gcd(f,SD)=1\). All primes up to 400 were checked. Every prime dividing \(D\) has the nonsingular residue solution \((U,V,Z)=(1,0,f)\) away from characteristics 2 and 3. All odd primes dividing \(S\) are 1 modulo 4. For each of these, \(-1\) is a sixth power (use the cyclic unit group); since \(D\equiv-f^6\pmod p\), there is a nonsingular solution with \(U=0\). At every other prime \(p>400\) the plane sextic has good reduction, genus 10, and at least \(p+1-20\sqrt p>0\) projective points by Hasse–Weil. Any such point lifts. A real positive solution exists by continuity. The two factorizations in the verifier are checked by multiplication and primality tests.

For the supplemental orientation, \(S=10824753654794\), \(D=S-1\). A solution gives an affine point with nonzero ordinate on
\[
 Y^2=X^3+D^3 S^2,\qquad X=-DS(U/Z)^2,\quad Y=D^2S(V/Z)^3.
\]
PARI/GP 2.17.2 computes rank bounds \([0,0]\) and trivial rational torsion, eliminating this branch at every height. At the good primes 7, 61 and 79, independent point counts give 3, 76 and 97, respectively. Any two of these orders are coprime, independently bounding every primary component of rational torsion. A planted nonintegral point on a different curve checks the projection formula. [PARI verifier](supplemental-rank.gp) · [Output](supplemental-rank.txt) · [PARI rank documentation](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellrank)

For the last catalogue orientation, the norm of (Z/U)³+√S in the real quadratic field ℚ(√S) is D(V/U)⁶. Its ordinary class number is prime to three by the unconditional bounds on its regulator and quadratic L-value. Fourteen certified principal ideal powers and a verified noncube unit give 384 possible global cube classes. The primes 7, 19, 31, 271, 13 and 61 eliminate all of them. Thus the known three-term identities in this input catalogue admit no linked five-term completion at any rational scales. [Full descent and verification](real-pair/README.md) · [Class-number estimate](../r9-linked-class/README.md) · [Independent analytic audit](../r9-class-audit/README.md)

## Earlier exact height check of the last catalogue curve

Here \(S=2451910157011021615957946\), \(D=2438846590886845507798417\), and \(f=4853\). The prime factors of \(S\) are 2, 37, 1409, 1663681 and 14134868843801, each with exponent 1. At any \(p\mid S\), if \(p\mid V\) then \(p\mid Z\), \(U\) is a unit by primitivity, and the right-hand valuation of \(Z^6=S U^6+D V^6\) is precisely 1, a contradiction. Therefore \(V,Z\) are units modulo \(S\). At primes away from \(S\), a divisor of both \(V,Z\) would also divide \(U\), so \(\gcd(V,Z)=1\).

The ratio \(Z/V\) modulo \(S\) belongs to the 144 sixth roots of \(D\). Each prime-root list is independently checked by exponentiation and by its full size \(\gcd(6,p-1)\); CRT multiplication gives all 144 values. Fix a root \(c\) and set \(W=\lfloor D^{1/6}\rfloor=11601\). Any solution of height \(Z\le B\) yields \((Z,WV)\) in the square \([1,B]^2\) and in the lattice generated by \((S,0),(c,W)\). Integer Gauss reduction preserves the lattice. If its new positively oriented basis is \((x,y),(t,w)\), then the second coefficient \(k\) has \(|k|\le B(|x|+|y|)/(SW)\) by the inverse matrix. At each \(k\) the inequalities \(1\le jx+kt\le B\), \(W\le jy+kw\le B\) give an exact integer interval for \(j\).

The fast verifier checks this interval by modular bitsets. For each modulus it keeps a position only if \(\gcd(Z,V,m)=1\) and \(Z^6-DV^6\) belongs to \(S\) times the complete set of sixth-power residues. On a prime modulus and nonzero \(k\), homogeneity lets the table use \(j/k\); at composite moduli both coefficients are evaluated directly. Remaining candidates undergo the exact sixth-root test on \((Z^6-DV^6)/S\). At \(B=10^{19}\) the search covered 506,247,058,178 lattice entries. Three passed the modular screens; none was an exact sixth power. Since both source groups of bases have gcd 1, a primitive solution here gives the same primitive right-hand base in the original five-term equation. [Bound and check counts](wheel-10000000000000000000.json) · [Lattice and root code](height.py) · [Bitset scan](wheel.py)

A direct individual-point sweep independently counted all 506,012 lattice entries at \(10^{16}\) and tested 47 exact roots after its shorter sieve. Both implementations found no witness. The tests include the nonintegral planted point \((1/3,1/3)\) on \(365X^6+364Y^6=1\), agreement against a naive bounded search on that curve, signed-coefficient bitset checks, and twenty planted local equations. [Direct enumeration](height-10000000000000000.json) · [Audit output](audit.json)

```sh
python3 linked.py
python3 common.py
python3 verify.py
gp -fq -s 256M supplemental-rank.gp
python3 height.py 10000000000000000
python3 wheel.py 10000000000000000000
```
