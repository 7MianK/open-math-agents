# Independent rational ratios drawn from equal-sum identities

We searched for $r_1^6+\dots+r_5^6=1$ by taking each positive ratio independently from an integer-base graph of published sixth-power identities. Its 1,988 distinct normalized identities have 12,793 distinct bases. Two bases are adjacent when they appear anywhere in the same identity. Within each connected component every pair of unequal bases supplies the ratio of the smaller to the larger. The five ratios may come from different components, use different paths and denominators, and repeat. The exact search found no five-term solution. It recovered a genuine seven-term solution from its denominator structure.

| Graph pool | Raw pairs of vertices | Distinct ratios surviving $2,3,7$ | Maximal denominator groups compatible with five terms |
|---|---:|---:|---:|
| Both endpoints in one identity | 45,761 | 7,834 | 1 |
| Endpoints in one of the 809 connected components | 8,520,084 | 162,123 | 30 |

The input includes three-versus-three, two-versus-five, one-versus-seven, and identities with eight or more terms in total. Each source equality was verified by exact exponentiation. The graph connects equal integer bases across the primitive normalized source identities. Multiplication of ratios along a path telescopes to the ratio of the endpoints. This construction does not assert an exclusion for ratios formed by completely arbitrary multiplicative rescaling at every intermediate vertex. [Input builder](sources.py) · [Component generator](connected.py) · [Input fingerprints](source-digests.json)

## Highest denominator prime and exponent

For each $p\in\{2,3,7\}$, a rational solution with five summands has no negative valuation at $p$. Otherwise, after clearing the minimal valuation, between one and five unit sixth powers sum to zero modulo $8,9,7$ respectively. Every such unit contributes one and every nonunit contributes zero. Once the five ratios are integral locally, their unit count is exactly one at each of the three primes. The unique unit ratio satisfies $r_i^6\equiv1\bmod p^6$ since the other four sixth powers are multiples of $p^6$. It is therefore enough to retain ratios passing this condition individually, label them by the subset of primes at which they are units, and require the five labels to partition $\{2,3,7\}$.

For a ratio $a/b$ in lowest terms, $0<a<b$ so some prime divides $b$. Among all denominators of a putative solution let $p$ be the largest prime factor, then take the largest $e=v_p(b)$ present. Ratios in this maximal group have $p$ as their largest denominator prime, with exponent exactly $e$. On multiplying the equation by $p^{6e}$ and reducing modulo $p^6$, one obtains
$$\sum_{i\text{ in the maximal group}}\big(a_i/(b_i/p^e)\big)^6\equiv0\bmod p^6.$$
Other terms and the right side vanish. The group therefore contains at least two terms. For each of 1,941 possible $(p,e)$, the program enumerates groups of two, three or four by matching sums of two residues. A group of five contains all terms and therefore has a unique unit at 7. After fixing it the other four can again be matched in pairs. All matches preserve multiplicities and the disjoint unit labels. [Exact modular search](maximal.py) · [All 30 surviving groups](connected-top.json)

There are no groups of two or five, one group of three, and 29 groups of four. For every four-term group the omitted rational sixth power $1-\sum r_i^6$ is either nonpositive or fails an exact sixth-root test. In the three-term group the ratios are
$$294/16967,\quad378/5687,\quad882/1175.$$
Their residual is $18\bmod43$ and cannot be a sum of two rational sixth powers. Since $-1$ is a nonsquare modulo 43, two units cannot have vanishing sum of sixth powers there; a rational representation of this unit residual must be 43-integral. Direct enumeration of the sixth-power residues excludes 18. Thus for every surviving maximal group the remaining one or two ratios can even be sought outside the graph without a height bound. This last conclusion fixes the displayed maximal-group entries and the right side 1. [Exact recovery](recover.py) · [Arithmetic verification](verified.json)

## Moving both the right side and the final summand

For each surviving four-term group we additionally fixed only the relative sizes of those four entries and looked for arbitrary rational positive $F,E$ satisfying $F^6-E^6=K$, where $K$ is the sum of their primitive integer sixth powers. The 29 primitive four-tuples have maximum base from 232 to 238,416,750. The existing four-factor cyclotomic descent gave 25,820 coefficient allocations. The 44 modular conditions left 58. Every remaining allocation has $3AB$ square for the coefficients of $f^2+fe+e^2$ and $f^2-fe+e^2$. The elliptic curve $Y^2=X^3+3X^2+9X$ then forces $f/e=0$ or $1$, excluding positive $F>E$. Therefore none of these four-tuples can be completed even on releasing both original endpoints and allowing all rational scales. [Four-tuples](quartets.json) · [Certified factorization and sieve driver](release.py) · [Allocations](released.txt) · [Underlying descent](../r14-seven-compression/README.md)

The direct-edge maximal group at 11 also occurs in the earlier one-versus-seven catalogue work. The connected-graph search lets all five source ratios vary independently. The known identity below is recovered from its four highest-denominator terms and three lower-denominator terms:
$$859375^6=237006^6+340802^6+545160^6+616098^6+670062^6+695919^6+698376^6.$$
An independent enumeration checks all eligible maximal groups for this control and for a separate planted modular example. [Positive controls](verify.py) · [Verified output](verified.json)

## Reproduction

The files donors.json, ratios.json and connected.json supply the verified graph inputs directly. The three CSVs originally used are the public Power Sums exports for categories 6-3-3, 6-1-7-coprime-7 and 6-2-5. The other inputs are the EulerNet database and the MathWorld sixth-power page. The fingerprints in source-digests.json are listed in this order. [Power Sums](https://powersums.jorisperrenet.com/) · [EulerNet](http://euler.free.fr/database.txt) · [MathWorld](https://mathworld.wolfram.com/DiophantineEquation6thPowers.html)

~~~sh
python sources.py three.csv seven.csv two-five.csv euler.txt mathworld.html
python connected.py
python maximal.py connected
python recover.py connected
python verify.py
python release.py
~~~

The final command uses PARI/GP, SymPy, GMP, a C++17 compiler and the adjacent cyclotomic descent implementation. The graph generation and matching use only the Python standard library.
