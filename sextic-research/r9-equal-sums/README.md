# Four summands with equal pair sums

Suppose positive integers satisfy

$$a+b=c+d,\qquad a^6+b^6+c^6+d^6+e^6=f^6.$$

There is no such solution with $f\le 1,000,000$. For arbitrary height, the local representations of $f^6-e^6$ by the four constrained summands have the complete description below. Infinitely many endpoint ratios are locally soluble at every place. Global existence at larger heights remains open.

## Complete local scalar test

Write $S(x,y,z)=x^6+y^6+z^6+(x+y+z)^6$. The signed coordinates $(a,b,-c,-d)$ sum to zero, so their sixth powers give precisely this ternary form. For $K\in\mathbb Q_p^*$ put $v=v_p(K)$ and $u=p^{-v}K$. The table gives necessary and sufficient conditions for $S=K$ over $\mathbb Q_p$. All congruences on $v$ are modulo 6.

| Prime | Allowed valuation and unit |
|---|---|
| 2 | $v=1,\ u\bmod 8\in\{1,5\}$ or $v=2,\ u\bmod8\in\{1,5,7\}$ |
| 3 | $v=0,\ u\bmod9\in\{2,4\}$ or $v=1,\ u\bmod9\in\{1,4,7\}$ |
| 7 | $v=0,\ u\bmod7\in\{2,3,4\}$ |
| 23, 31, 43 | $v=0$, every unit |
| Every other prime | Every nonzero scalar |

Every positive real value admits positive pair-sum representations, for example by scaling $(1,4,2,3)$.

**Exceptional primes.** Permute a primitive integral vector of four signed coordinates to put a unit first, then divide all four by that coordinate. Write the result $(1,i,j,-1-i-j)$. At 2 and 3 enumerate $i,j$ modulo 32 and 27 respectively. Every output has valuation less than the modulus exponent, with enough precision left to determine the unit modulo 8 or 9. These computations give the first two rows. The local unit group structure gives the unit sixth powers as exactly the units congruent to 1 modulo 8 at 2 and modulo 9 at 3.

At $p=7,23,31,43$ enumerate $i,j\bmod p$ and multiply the resulting values by all nonzero sixth powers. Zero never occurs. At 7 the possible nonzero values are 2, 3, 4. At each of 23, 31 and 43 every nonzero residue occurs. Once a representative of the required class is found, the ratio of the desired unit to its unit part is a sixth power by Hensel lifting. Scaling all bases produces the scalar. This argument also proves sufficiency at 2 and 3. Before scaling, a representative can be perturbed inside its open scalar class to avoid zero or repeated unsigned coordinates.

In particular, at $p=23,43$, for all natural $a+b=c+d$,

$$v_p(a^6+b^6+c^6+d^6)=6v_p(\gcd(a,b,c,d)).$$

The Lean file proves these two identities in the kernel, using its convention $v_p(0)=0$.

**All remaining primes.** For each prime $5\le p\le400$, enumerate the same normalized vectors. For each prime outside the four exceptional primes this finds a zero at which the four fifth powers differ in at least two positions. This gives a smooth affine zero of the ternary form, since its derivatives are $6(x_i^5-x_4^5)$ for $i=1,2,3$. At $5,11,61$ explicit witnesses are $(1,2,3,4)$, $(1,0,1,9)$, and $(1,3,28,29)$ respectively.

For $p>400$ consider the projective plane sextic $S=0$. At a geometric singular point, every coordinate in the signed quartet would have the same nonzero fifth power. Once the first is normalized to 1, this gives $1+\zeta^i+\zeta^j+\zeta^k=0$ for a primitive fifth root of unity in characteristic $p$. The absolute norms of these 35 algebraic integers in characteristic zero have the following distribution.

| Norm | 1 | 11 | 16 | 61 | 256 |
|---|---:|---:|---:|---:|---:|
| Multiplicity | 10 | 12 | 4 | 8 | 1 |

Compute the norm as the determinant of multiplication in the integral basis $1,\zeta,\zeta^2,\zeta^3$. Reduction of any zero modulo $p\ne5$ would force $p$ to divide its norm. The curve is therefore geometrically smooth for $p>400$ and geometrically integral by Bézout. Its genus is 10, so the Hasse–Weil bound $p+1-20\sqrt p>0$ gives a smooth rational point.

For every prime with a smooth zero, take an arbitrary nonzero $K\in\mathbb Q_p$. Choose an integer $j$ such that $p^{6j}K\in p\mathbb Z_p$, lift the zero to the fibre $S=p^{6j}K$ along an invertible partial derivative, and multiply all coordinates by $p^{-j}$. This proves universality outside the six exceptional places.

## Endpoint obstructions specific to the equal-sum condition

For $(f,e)=(900421,362693)$, $K=f^6-e^6$ fails exactly the condition at 23 among all local tests above. For $(461695,412609)$ it fails exactly the condition at 43. Each failing valuation equals 1. Scaling either endpoint pair together multiplies $K$ by a rational sixth power and preserves the obstruction. At the obstructing prime the unrestricted four-sixth-power form has a smooth zero, respectively $(1,0,2,7)$ modulo 23 and $(1,0,1,3)$ modulo 43. Thus both endpoint pairs pass the unrestricted four-summand test at every place.

There are also infinitely many ratios passing the constrained local test. Let $M=2\cdot3\cdot7\cdot23\cdot31\cdot43$, $D=8\cdot9\cdot7\cdot23\cdot31\cdot43$, $K_0=1^6+4^6+2^6+3^6=4890$, and $h=6^5K_0M^6$. For every $k\ge0$ take

$$e=1,\qquad f=1+h(1+Dk).$$

For each of the six exceptional primes, the ratio

$$\frac{f^6-1}{(6M)^6K_0}
=(1+Dk)\,\frac{(1+t)^6-1}{6t},\qquad t=h(1+Dk),$$

is congruent to 1 modulo respectively $8,9,7,23,31,43$. Indeed the second factor differs from 1 by a polynomial in $t$ with zero constant term and coefficients in $\tfrac16\mathbb Z$, and $v_p(t)$ is sufficiently large. Both factors are units and their product is a local sixth power. Every other finite place is universal. This progression exhibits positive endpoint ratios with unbounded numerator.

## Exhaustive search

For a primitive integer solution the sixth-power residues at $2,3,7$ imply exactly one summand among the five is a unit at each prime. At 2 use modulo 8 and at 3 modulo 9. At 7 use modulo 7. If the right side is divisible by the prime, every summand is divisible by it, contradicting primitivity. As $a+b=c+d$, a unique unit among those four would violate their linear relation modulo the prime. Consequently $42$ divides each of $a,b,c,d$, and $e,f$ are coprime to 42. Scaling a primitive solution preserves divisibility of the paired bases by 42.

Write $f/e=F/E$ in lowest terms, $F>E>0$. Membership of $F^6-E^6$ in the local images is invariant under common endpoint scaling. If exactly one endpoint is even then $v_2(F^6-E^6)=0$, ruled out. If exactly one endpoint is divisible by 3 or 7 then the unit class is $1$ or $-1$ modulo 9 or 7 respectively, both excluded by its row. Thus both endpoints are prime to 42. Their sixth powers agree modulo 8, 9, and 7. The valuation classes in the table then force

$$F^6\equiv E^6\pmod{2^7\cdot3^6\cdot7^6}.$$

Enumerate the sixth roots of unity in each of these three prime-power rings and combine all choices by CRT. For each $E$ prime to 42 enumerate $F\equiv rE$ with $E<F\le10^6$ for each combined root $r$. Apply coprimality and the exact local table. Precisely 57 reduced endpoint ratios remain. The least $F$ is 51437, with $E=20333$.

For each reduced ratio take every integer scale $k\ge1$ with $kF\le10^6$, giving 106 endpoint pairs. Divide the four paired bases by 42. Set $L=\lfloor(kF-1)/42\rfloor$ and $T=((kF)^6-(kE)^6)/42^6$. Enumerate every possible common sum $2\le H\le2L$. Each pair contribution is

$$P_H(i)=i^6+(H-i)^6,\qquad \max(1,H-L)\le i\le\lfloor H/2\rfloor.$$

Discard $H$ when $P_H(i)+P_H(j)=T$ is already impossible modulo an enumerated modulus. On the remainder $P_H(i)$ is strictly decreasing, so a two-pointer search over $i\le j$ checks every possible target equality. The unsigned 128-bit operations are exact because $F^6\le10^{36}<2^{128}$ for the actual endpoints, and each term in the normalized search is less than $(10^6/42)^6$. Three planted controls span equal and distinct paired bases. The search returned no witness in 4,719,968,501 exact comparisons.

## Reproduction

From this directory run

```sh
python local.py
g++ -O3 -Wall -Wextra -std=c++17 midpoint.cpp -o /tmp/sextic-midpoint
/tmp/sextic-midpoint < endpoints.txt
```

The Python calculation verifies that the regenerated list agrees exactly with `endpoints.txt`. The C++ certificate bounds $f$ itself. Larger integer scales of the same rational endpoint ratios remain possible. The result of the C++ run is in `midpoint.log`.

For the two prime-valuation identities, from `/workspace/lean-check` run

```sh
~/.elan/bin/lake env lean /workspace/scratch/sextic/r9-equal-sums/EqualSum.lean
```
