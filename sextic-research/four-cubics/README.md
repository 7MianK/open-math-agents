# Four selected cubes summing to the right-hand cube

Suppose positive integers satisfy

$$F^6=A^6+B^6+C^6+D^6+E^6,\qquad F^3=A^3+B^3+C^3+D^3.$$

**The four selected bases must be pairwise distinct. They cannot form an arithmetic progression or a geometric progression.** These exclusions hold at every scale. The existence of a solution with four other distinct bases remains open. If just two positive cubes were to sum to $F^3$, Fermat's Last Theorem for exponent three already excludes it.

## Integral normalization

Write three selected bases as $B=gb, C=gc, D=gd$ with $g>0$. Put $S=b^3+c^3+d^3$ and $P=(bc)^3+(bd)^3+(cd)^3$. Squaring the cubic identity and using the sextic one gives

$$(E^2)^3=g^3\,2(A^3 S+g^3 P).$$

It follows that $g\mid E^2$. Thus $z=E^2/g$ is an integer satisfying $z^3=2(A^3 S+g^3P)$. This argument works for every common divisor of the three bases.

Divide a proposed sextic solution by the common gcd of the six bases. For each $p=2,3,7$, the sixth powers are 0 or 1 modulo 8, 9, or 7 respectively. There can be only zero or one unit among the five summands. The zero case contradicts primitivity because $p$ then divides $F$. If $E$ were the unique unit, the cubic identity would instead force $p\mid F$. Consequently $42\mid E$, and exactly one of the four selected bases is a unit at each of the three primes. Relabel that unit $A$, separately at each prime. For the others put $r=\min(v_p(B),v_p(C),v_p(D))\ge1$ and choose $g=p^r$.

## The three local constraints

* At 2, $z$ is even. Its cube is a multiple of 8, giving $4\mid S$ since $A$ is odd. At least one of $b,c,d$ is odd. The divisibility forces exactly two to be odd; their sum is zero modulo 4. Thus precisely two of the three unscaled valuations attain the minimum, and the two odd parts at the minimum are distinct modulo 4.
* At 3, cubes modulo 9 are $0,1,-1$. The sum of three such residues has an integer representative between −3 and 3. Twice this sum, multiplied by the unit cube $A^3\equiv\pm1$, cannot be either $1$ or $-1$ modulo 9. Therefore $3\mid z$. As $27\mid z^3$ and $27\mid g^3$, one has $27\mid S$. Exactly two of the three normalized entries are units: one unit is impossible modulo 3; three mixed-sign units are also impossible modulo 3, and three equal-sign units sum to $\pm3$ modulo 9. The two units $b,c$ have $9\mid b+c$, since $27\mid b^3+c^3$ and $v_3(b^3+c^3)=v_3(b+c)+1$ for opposite unit residues. The formal proof verifies this conclusion by a finite calculation modulo 27.
* At 7, if $7\mid z$ then $343\mid S$. Otherwise $2A^3S$ is a unit cube, so $S\equiv\pm3\pmod 7$. Each unit cube is $\pm1$, requiring all three entries to be units with the same cubic residue. In this second case $E^2=7^r z$ gives even $r$ and a square unit $z$. Hence $z^3\equiv1\pmod 7$ and the common residue of $b^3,c^3,d^3$ is the opposite of $A^3$. In the first case the unit residues cancel. They must consist of one opposite pair and the third entry must be divisible by 7. In particular the minimum valuation is attained at least twice.

The 2-adic statement alone proves distinctness. Only $A$ is odd, and among the three even bases the normalized even entry and the two opposite odd residues modulo 4 are all different. Four terms in arithmetic progression have zero, two, or four odd entries. For a geometric progression with a nonzero rational ratio, its valuations form an arithmetic progression. They are either all equal, contradicting the unique unit, or all distinct, contradicting the required double minimum among the three even entries. Dividing by a common integer preserves both kinds of progression.

## Lean verification

[FourCubics.lean](FourCubics.lean) was checked using Lean 4.33.1 with mathlib. It formalizes the integral cubic reduction, the divisibilities and normalized residue patterns at 2 and 3, the 7-adic dichotomy, and Fermat's theorem for the two-base case. The theorem `Sextic.FourCubics.no_repeated_four` directly rules out repetition at arbitrary scale, using 2-descent in the all-even case. Only the repeated base is assumed positive in that theorem. The progression exclusions above follow from the proved prime-2 conditions. The theorem `omitted_above_smaller` shows the omitted fifth base exceeds the second-largest selected one, so any repetition involving it can only be with the largest selected base. All nine axiom audits list only `propext`, `Classical.choice` and `Quot.sound`.
