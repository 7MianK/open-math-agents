# Fixed-field positive-point census and successive two-descents

Across two batches of primitive planted triples, twenty complete genus-31 curves acquired witnesses at every completion, an explicit positive quartic point of infinite order, and positive-rank lower bounds from PARI for both reciprocal elliptic quotients. The first batch includes all new square-free fields for primitive triples with largest coordinate at most 15. The second extends the largest coordinate through 22 and omits the first batch. The lists intentionally omit the nine quadratic fields of the earlier survey. Cases for which the witness finder failed to certify a place were omitted without assuming that such a failure proves local insolubility. [First batch](live-15.json) · [Additional batch](live-22.json)

The twenty supplied nontorsion points, their first 100 multiples, and the rational 2-torsion translates give 4,040 elliptic group entries. Of these, 1,000 lift to the quartic with nonzero difference, and 594 give positive pairs. They were tested against all 437 original residuals. The largest numerator of the fixed-sum difference parameter had 19,991 decimal digits. No original rational witness was found. Counts are by occurrence. [Constructive search](positive.py) · [Counts](positive.json)

Nineteen of the twenty complete curves are ruled out independently of any height bound by the quartic's Mordell–Weil sieve. The remaining quartic, $d=50225601$, $s=19$, seed 25, survived this particular sieve with 40 unresolved branches. A [separate reciprocal-quotient obstruction](../r10-elliptic-selmer/fixed-19-1-25.json) excludes that whole fixed-sum fibre. Thus none of these twenty curves remains an unexcluded source. [First-batch summaries](trees-15.log) · [Second-batch summaries](trees-22.log) · [Quartic survivor record](tree-50225601-19-1-25.json)

For the quartic quotient $E$, generate a full basis of two-Selmer covers. At good primes reduce a nonsingular point on each cover to get its Kummer image. At split primes use the square-class characters of $x-e$ at the three rational roots of the elliptic cubic; at nonsplit primes use just the rational root. The derivative determines the character at the two-torsion point. For each prime dividing the sixth-power-free part of the seed, the fixed-sum argument is integral and must be one of the complete roots of the sextic. Use finite-group enumeration at small primes, and these roots with Kummer characters at the remaining coefficient primes.

A global point too must be in one of these Selmer classes. To recognize rational representatives for a class, compare the reductions of sums of the available elliptic points and rational torsion with the complete Selmer basis at all selected primes. If exactly one global class is possible for a known rational point, its class has been determined. At a branch $Q=D+2^kS$ with known rational $D$, enumerate the admissible reductions of $S$, and intersect them with each of the global Selmer classes for $S$. When a surviving class has a known representative $S_0$, continue with $(D+2^k S_0,k+1)$. Branches with an unidentified representative or reaching the depth cap remain explicit unresolved leaves. At the large primes dividing the seed, local halving solves $(x^2-C)^2-4x(Q)x(x^2+Bx+C)=0$ and checks the sign by group addition. Exhaustion of the tree is an all-height contradiction. The per-curve files `tree-*.json` store all class restrictions and terminal leaves. [Implementation](mwtree.py)

The original planted direction on every one of the twenty curves gives an actual sextic point for the control residual $N=(x^6+y^6+z^6)/g^6$ after removal of the sixth-power content $g^6$. The entire tree kept a branch on these twenty controls. [First controls](control-15.json) · [Further controls](control-22.json)

~~~sh
python census.py 15
python census.py 22 15
python getmodels.py 15
python getmodels.py 22
python mwtree.py 15
python mwtree.py 22
python controls.py 15
python controls.py 22
python positive.py
~~~
