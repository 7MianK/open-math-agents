# A height bound for three cubic summands

Suppose three positive summand bases have cubes summing to $F^3$, and all five sixth powers sum to $F^6$. Divide the three selected bases and $F$ by their common gcd. **The normalized right-hand base must exceed 1,000,000.** The other two bases can have arbitrary rational denominators after normalization.

For each prime 2, 3 and 7, the complementary pair is integral over the local integers. Otherwise its sixth powers would sum to a number of negative valuation, since a sum of two unit sixth powers has valuation 1 at 2 and zero at 3 or 7. Counting sixth-power units modulo 8, 9 and 7 shows that $F$ is a unit and that exactly one base is a unit at each prime. The cubic equation places that exceptional base among the three selected inputs. Hence its sixth power agrees with $F^6$ modulo $p^6$.

Call the unique 7-unit $U$ and write the other two bases as $7x,7y$. Since $F^3\equiv U^3\pmod7$, $7\nmid F^3+U^3$. The sixth-power congruence implies $F^3\equiv U^3\pmod{7^6}$. Enumerating these three unit classes and intersecting the exact differences with the sums $(7x)^3+(7y)^3$ leaves 64 primitive cubic identities after the 2 and 3 tests. A second enumerator uses the gap $F-U$ and exact divisors to reconstruct the two free terms. Its outputs agree with the first.

For each remaining triple divide the sixth-power residual by $42^6$. A representation by two rational sixth powers requires that, after removing a power $p^{6m}$ with $m$ the minimum local valuation of the two bases, the residual is 1 or 2 modulo 8, 9 or 7, respectively. The successive tests exclude all 64 rows, with counts 46, 14 and 4. The [independent verification](audit/README.md) checks the precise argument for rational denominators.

Reproduce with a C++17 compiler, Python 3, SymPy and PARI/GP:

```sh
g++ -O3 -std=c++17 -Wall -Wextra census.cpp -o /tmp/sextic-cubic-census
/tmp/sextic-cubic-census 1000000 /tmp/sextic-cubic-main.txt
cmp /tmp/sextic-cubic-main.txt seeds.txt
python3 check.py
```

The primary script also proves all residual prime factors and records redundant obstructions at larger primes. The independent proof only requires the residue tests at 2, 3 and 7.
