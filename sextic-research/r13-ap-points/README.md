# Rational points on the two elliptic quotients of a three-term arithmetic progression

The input contains the 3,821 primitive target triples remaining after the R12 root tests. For target 45, $(F,A,B)=(33827,19490,3906)$ and $N=16829761372931924273$. Its direct elliptic quotient has rank one and trivial torsion. **If a positive source point for this target has primitive center $z\le 2.5\cdot10^{71}$, its direct elliptic image generates the full Mordell–Weil group.** An exhaustive search in the required Kummer class gives $\widehat h(G)>18.363786$ for a generator. Its actual coordinates remain unknown. [Source data](../r12-ap-reverse/root-survivors.json) · [Class data](labels45.jsonl) · [Search results](class45.log)

## What a rational point reconstructs

For $m=2,3$, write $c=5-m$ and
$$E_{m,N}\colon Y^2=X^3+30NX^2+30mN^2X+6mN^3.$$
Put $s=X/(mN)=a/b$ in lowest terms, $b>0$, and write $N=k w^2$ with $k$ square-free. Put $C_m(a,b)=m a^3+30a^2 b+30ab^2+c b^3$. An affine elliptic point is equivalent to $bC_m(a,b)=k u^2$, giving $Y=mN^2 u/(w b^2)$ up to sign. The cubic $C_m(T,1)$ has no rational root, as verified by a root-free reduction at a good prime. For an AP source point the further requirements are that $s$ be a positive rational square and $|Y|/(mN^2)$ a rational cube. The direct value is $s=(d/z)^2<1$, the reciprocal value $s=(z/d)^2>1$. Reconstructing either one and checking $H(d,z)=Nt^6$ is sufficient. [Exact inverse and group operations](lift_points.py)

## Search on all 7,642 elliptic curves

For each odd $p>3$ dividing $k$, exactly one of these two possibilities holds for primitive $a,b$: $p\mid b$ or $s\bmod p$ is an affine root of $C_m(T,1)$. Each allocation gives a lattice $b=Dh,\ a\equiv rDh\bmod M$, where $D$ is the product of denominator primes and $M$ the product of the other primes. There are 99,944 lattice directions across all inputs and both quotients. In each signed rectangle $|a|\le B,\ 1\le b\le B$, the two-dimensional enumeration intersects exact integer inequalities. A separate Euclidean floor-sum verifies the total number of lattice vectors directly by denominator. The programs check unit quadratic residues and then use GMP integer square roots. Every recovered control satisfies the original binary quartic exactly. [Directions](directions.py) · [Square test](points.cc) · [Independent counts](audit.json)

At $B=10^{10}$ the search finds no affine rational target point among 426,136,718 vectors and 1,416,033 primitive exact checks. The adaptive box uses $B=\max(10^{10},\lfloor50\sqrt{k}\rfloor)$ on all targets, with $600\sqrt{k}$ on sixteen targets prioritized by the intermediate joint sieve. Its maximum $B$ is 62,005,836,882,979. There are 1,078,066,194 vectors and 3,188,647 primitive exact checks, again with no affine rational target point. Both searches recover five rational control points. These boxes allow arbitrary signs for $a$ and need neither $a$ nor $b$ to be squares. [Uniform counts](point.log) · [Adaptive counts](dynamic-point.log) · [Selected targets](joint-labels.json)

## Canonical heights

Use the normalization $\widehat h(P)=\tfrac12\lim 4^{-j}h(s(2^jP))$ with $h(a/b)=\log\max(|a|,b)$. The twist isomorphism to $E_{m,1}$ changes the fixed coordinate by a constant factor, which disappears in the limit. Tangent duplication in $s$ gives
\[
\begin{array}{c|ll}
 m&U(s)&V(s)\\\hline
2&s^4-30s^2-12s+135&4s^3+60s^2+60s+6\\
3&3s^4-60s^2-16s+220&12s^3+120s^2+120s+8
\end{array}
\]
with $s(2P)=U(s)/V(s)$. Homogenize to degree four. Bézout identities in the affine chart and the reciprocal chart give common integer divisibility bounds 61,038 and 488,304 for the respective pairs of evaluated forms: select the chart whose denominator is a unit at each prime. In the real chart of modulus at most one, the sum of the absolute values of the Bézout coefficients also bounds the loss of size. Together these give
$$h(s(2P))\ge4h(s(P))-\log L_m,\qquad L_2=1406871,\quad L_3=4026376.$$
Iterating yields $\widehat h(P)\ge h(s(P))/2-(\log L_m)/6$. On each of the 7,642 target curves this proves that every affine rational point has canonical height exceeding 9.153445 on the direct curve or 8.978195 on the reciprocal curve. The adaptive box strengthens these lower bounds for larger $k$. The explicit height computation verifies both polynomial identities and every Bézout coefficient using exact arithmetic. [Height proof and constants](height_bounds.py) · [Exact bounds](height_bounds.json)

## The remaining rank-one search

The only locally compatible 2-Selmer labels at index 45 are 1 on the direct quotient and 2 on the reciprocal quotient. In the cubic field, let $\theta$ denote the corresponding root of $x^3+30x^2+30mx+6m$, with the reciprocal root given by $6/\theta_2$. The elliptic Kummer class is $X-N\theta=N(ms-\theta)$ modulo squares. At the two primes
$$p_1=740945129,\qquad p_2=22713910537,\qquad N=p_1p_2,$$
the ideal valuation vectors of the required labels, modulo two, are $(0,1,1)$ and $(0,1)$ respectively, for both curves. Only one prime above each rational prime has parity zero, and its residue degree is one. [Selmer pairing outcome](../r13-ap-selmer/final.jsonl) · [Recomputed ideal valuations and roots](labels45.jsonl)

If $p_i\mid b$, the equation $bC_m=Nu^2$ and $\gcd(a,b)=1$ imply $v_{p_i}(b)$ is odd. Then $v_{\mathfrak p}(N(ms-\theta))=1-v_{p_i}(b)$ is even at every $\mathfrak p\mid p_i$, contrary to these vectors. Hence both $p_i$ are prime to $b$. At the unique even place, reduction gives $ms\equiv\theta\bmod\mathfrak p$. The resulting CRT residues for $a/b$ modulo $N$ are 6021964732020932168 on the direct curve and 3331574537895439997 on the reciprocal curve.

Every prime $\ell\mid b$ away from $m$ has $v_\ell(C_m)=0$, so $v_\ell(b)$ must be even. If $m\mid b$, the term $m a^3$ shows $v_m(C_m)=1$ since $m\mid30$ and $m\nmid a$. Therefore $b=t^2$ or $b=mt^2$. For each kernel $e=1,m$, enumerate $t$ with $et^2\le10^{18}$ and test all $|a|\le 10^{18}$ congruent to $ret^2\bmod N$. There are 3,284,457,050 root/denominator pairs, 390,301,221 possible numerators and 94,675 primitive exact checks. No target point was found. All four planted points are recovered, including both nonsquare denominator kernels. [Class-specific enumerator](class45.cc) · [All four controls](class45-points.txt)

The direct curve has rank one, trivial torsion and a one-dimensional 2-Selmer group. [Independent certified rank and torsion results](rank45.json) Its generator $G$ therefore has the unique nonzero Kummer class, as does any physical image. The class-specific search forces $\widehat h(G)>\tfrac12\log(10^{18})-\tfrac16\log(1406871)>18.363786$. For a primitive progression $s=(d/z)^2$, hence $h(s)=2\log z$. The sum of the absolute coefficients in either homogeneous direct duplication form is at most 178, giving $\widehat h(P)\le\log z+\log(178)/6$. All physical images are odd multiples of $G$. An odd multiple other than $\pm G$ has height at least $9\widehat h(G)$, implying $z>2.5266\cdot10^{71}$. This proves the initial assertion for the stated rounded bound. The program also forces height above 18.188536 for any point in the required reciprocal class, on which only the rank interval $[0,2]$ is certified.

## Attempts to recover a generator

Basis 2-covers were searched for the 160 smallest square-free twists, including both quotient curves, at naive parameter height 9,000. Four early joint candidates also had bounded searches at one million, with three timeouts recorded as such. The two searches on index 45 at one million completed. To target compatible labels, including sums of basis elements, the code constructs the conic given by the quadratic coefficient of $\beta Z^2$ in the cubic field, parametrizes it, and imposes the remaining linear coefficient as $-N$ times a square. It minimizes and reduces the resulting genus-one quartic, maps found points back to the original elliptic curve, and verifies the equation exactly. Sixteen intermediate candidate targets were searched up to parameter height 65,536. The files record timeouts. The explicit controls produce genuine rational points, including the nonintegral source $(d,z,t)=(15473,42459,43)$ after group operations and direct sextic verification. None of these searches produced the coordinates of an elliptic point on an actual target. [Compatible quartics](conic.gp) · [Point and group reconstruction](lifts.json) · [Quartic search records](conic-65536.jsonl)

## Reproduce

Run in this directory with Python, SymPy, PARI/GP 2.17.2, C++17 and GMP. The cubic field and Selmer computations import the adjacent R12 and R13 source directories. The two temporary rectangle files can be discarded after the GMP scans.

~~~sh
python field_data.py
g++ -O3 -std=c++17 points.cc -lgmpxx -lgmp -o /tmp/r13ap-points
python directions.py 10000000000 > directions.log
/tmp/r13ap-points < lines.tmp > points.txt 2> point.log
python directions.py 10000000000 50 600 > dynamic-directions.log
/tmp/r13ap-points < dynamic-lines.tmp > dynamic-points.txt 2> dynamic-point.log
cat ../r13-ap-selmer/filter.gp labels45.gp | gp -fq -s 192M > labels45.jsonl
python class45.py > class45-directions.txt
g++ -O3 -std=c++17 class45.cc -lgmpxx -lgmp -o /tmp/r13ap-class45
/tmp/r13ap-class45 1000000000 1000000000000000000 < class45-directions.txt > class45-points.txt 2> class45.log
python covers.py 160 9000 > covers.log
python selected.py 65536 joint-labels.json > joint.log
python lift_points.py > lift.log
python height_bounds.py > height_bounds.json
python audit.py > audit.json
~~~
