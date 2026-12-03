# Rational-scale exclusions for primitive positive quartet shapes

Let the four specified summands be $t a,t b,t c,t d$, with rational positive $t$, $1\le a\le b\le c\le d$ and $\gcd(a,b,c,d)=1$. Write $K=a^6+b^6+c^6+d^6$. A putative solution implies rational $F>E>0$ with $F^6-E^6=K$ by division by $t$. The search places no upper bound on the two missing bases or their denominators.

The code retains the coefficient allocations and 44 modular tables from the [cyclotomic sieve](../cyclotomic/scan_shapes.cpp). The primitive integer versions $f,e$ of $F,E$ give the four homogeneous cyclotomic factors $f-e,f+e,f^2+fe+e^2,f^2-fe+e^2$. Write $m,n,A,B$ for their sixth-power-free coefficients. The original sieve tests their possible valuations, the 44 modular conditions, and the previously proved obstruction when $3AB$ is a square. Any primitive ratio surviving the original sieve would be printed on a separate line.

The two products $mA$ and $nB$ represent $f^3-e^3$ and $f^3+e^3$ modulo rational cubes. Their odd prime cube-class supports are disjoint by coprimality of $f$ and $e$. Each odd prime with valuation not divisible by 3 in $K$ lies in exactly one such product. Each product must have a prime outside the tested support $S$, by the rank and torsion results for $X^3+Y^3=c$; each tested class has no rational representation of either required form with $f,e>0$, $f>e$. See [dyadic classes](../sphere-cube/checked.txt) and [the larger twist certificates](../cube-support/certify.txt). The special allocations at 3 satisfy the disjointness condition for every nonzero cube class, and the C++ program checks this point for every row. The program tests $S=\{2\}$, $\{2,73\}$ and $\{2,73,4861\}$. If fewer than two primes in the odd support of $K$ are outside $S$, the entire shape can be eliminated immediately. This last condition is counted directly.

In each log, `height` counts one height, including results with just the 44 finite tests and the full original test. Filter indices 0, 1, 2 identify the respective $S$. Each filter row reports the number of shape-wide raw exclusions, survivors before any finite test, survivors after the 44 finite tests, and survivors after the full original test. The counting units specify shapes or coefficient rows. “Survives” only denotes a necessary condition.

## Reproduction and arithmetic limits

From this directory:

```sh
g++ -O3 -Wall -Wextra -std=c++17 shape_scan.cpp -o compare
./compare tables.txt 51 80 > combined.txt
./compare tables.txt 81 100 > combined81.txt
python3 summary.py 51 100 combined.txt combined81.txt
python3 independent.py
```

The last command uses SymPy and adjacent cyclotomic Python scripts. The final summary independently checks sorted primitive shape counts, using the recurrence from the partition of all quadruples of a given height by their common gcd. The independent control compares the C++ raw allocation counts and complete finite-survivor sets against Python on 128 larger-height primitive shapes and 145 known sixth-power differences. It checks all three support tests by direct factorization on the planted cases. A targeted assertion checks $(6,10,16,51)$ and $K=73\cdot241289201$.

For $H\le100$, $K\le4\cdot100^6=4\cdot10^{12}$. Each special factor of 2 can increase the product of the sixth-free coefficients relative to $K$ by at most $2^6$; the special factor of 3 can increase it by at most $3^6$. Thus the full product is less than $1.87\cdot10^{17}$, safe for unsigned 64-bit arithmetic. The two quadratic-factor coefficients together contain no special factor of 2 and at most a factor 3 contributed by the special table, so $3AB\le9K$. Square-test multiplication stays in range; the integer square equality is verified after the square-root estimate. The largest prime sieve limit is 2,000,001; all squared-prime comparisons use unsigned 64-bit arithmetic or precede multiplication with the division bound. The largest residue index table uses $28^4=614656$ elements, within signed int. Counts use unsigned 64-bit integers.

## Completed result

Heights 51 through 100 contain 3,794,493 primitive unordered quartets and 1,096,552,180 coefficient rows. The 44 finite tests retain 7,653,348 rows. The basic two-column odd-support test eliminates every retained row, as does the older square test alone. In combination with the previous heights 1 through 50 (267,923 quartets), the complete range through 100 consists of 4,062,416 excluded quartet shapes at arbitrary rational scale. This is a restriction on the shapes of four summands of a possible solution, not a bound on the unconstrained equation.

Before the finite tests, the whole-$K$ support criterion eliminates respectively 222,872, 228,845 and 228,901 shapes on this new shell for the three sets $S$. The two upgrades remove an additional 5,973 and 56 shapes, respectively. These are overlapping sieve statistics, not additional solutions counted.
