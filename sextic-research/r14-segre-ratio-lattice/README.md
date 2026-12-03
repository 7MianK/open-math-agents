# Three free rational ratios on the multiplicative quartet

Write a prospective quintuple as e, tag, tah, tbg, tbh with f as the right-hand base. After clearing scales it is equivalent to

    f⁶ − e⁶ = t⁶ (a⁶+b⁶)(g⁶+h⁶)

for coprime positive integer pairs (f,e), (a,b), (g,h) and a positive rational t. The primitive pairs may be chosen separately. There is no equality in either of the following families.

* f≤280 and max(a,b)≤90, with no height bound on g,h or t.
* Both edge ratios independently drawn from the first 64 compensated ratios specified in [the input table](inverse-models.json), with no height bound on f,e or t. This allows all 2080 unordered pairs, including repetitions.

## One bounded endpoint and one bounded edge

A primitive edge norm H=a⁶+b⁶ is a unit at 3 and 7 and has 2-adic valuation 0 or 1. Its unit belongs to {1,2} modulo 9 at 3, to {1,2} modulo 7 at 7, and at 2 to {1} modulo 8 in valuation zero or {1,5} modulo 8 in valuation one. These follow by reducing the sixth powers. An inert odd prime (p≡3 mod 4) cannot divide H. The displayed equation forces f to be coprime to 42: at 3 or 7, if p|f the unit of f⁶−e⁶ is −1, outside the possible products {1,2,4}; at 2, if 2|f the odd unit on the left is −1 modulo 8, whereas both edges must have valuation zero and hence give 1 modulo 8. The valuation of each rational scale only changes the total by a multiple of six.

For each primitive endpoint let D=f⁶−e⁶. Taking the sixth-free representative K of D/(a⁶+b⁶), the remaining problem is exactly

    g⁶+h⁶ = K q⁶,    gcd(g,h)=1,    q positive integral.

Integrality of q follows by valuations because K is an integer with valuations in {0,…,5}. There are 17 surviving endpoint shapes after the first factor support tests and 2480 primitive edge shapes in the stated box. Exact wild and inert residue conditions leave 114 distinct K. The Gaussian factorization of g³+ih³ eliminates 108, and the coprime rational factors (g²+h²)(g⁴−g²h²+h⁴) eliminate the other six. [Inputs](models.json) · [Per-allocation witnesses](global.jsonl) · [Counts](global-summary.json) · [Descent derivation and controls](../r13-free-pair/README.md)

A constructive search independently tested the retained classes via g≡rh mod M, choosing M|K and r⁶=−1 mod M. Every prime in M is coprime to both coordinates, so CRT gives the complete set of root lattices. A Gauss-reduced basis enumerates the triangle 1≤g≤h≤5 floor(√M). With at most 216 root lattices per K, the individual bounds range from 39,336,547,584,855 to 157,965,576,290,672,567,798,410,699,499,725. The search visited 205742 vectors, with zero matches. Positive controls recover (g,h,q)=(44,117,5), (999983,1000003,1), and (1,1,1). [Lattice code](recover.py) · [Per-shape searches](search.json) · [Controls](controls.json)

## Two compensated edges and arbitrary endpoints

Take the first 64 distinct primitive edge ratios in ascending order of their first n in the prior dictionary n=(u⁶+v⁶)/d⁶, retaining the first occurrence of each reduced ratio u:v. The dictionary itself is ordered by n. The smallest is 44 to 117. Its first n is 164634913. [Dictionary](../r13-rational-pairs/pairs-4000-100000.tsv)

For each unordered pair let K be the sixth-free class of the product of the two edge norms. Then f⁶−e⁶=K q⁶ for a positive integer q. If K is square there would be a positive solution of y²=x⁶−1; the map (x,y)↦(x²,y) to Y²=X³−1 and the latter's rational group {O,(1,0)} exclude it. A cubic K would contradict Fermat's theorem for exponent three.

For other K distribute the odd prime powers of K between f³−e³ and f³+e³. Their gcd divides two. When f,e have opposite parity both factors are odd. When both endpoints are odd exactly one factor has 2-adic valuation one, which determines the other valuation modulo six. This yields coefficients A,B such that f³−e³=A r⁶, f³+e³=B s⁶. For each one, require that both A r⁶+B s⁶ and ±(A r⁶−B s⁶) are twice cubes. The sign of a cube is unrestricted. On each primitive projective chart it suffices to normalize a unit coordinate of (r,s) to 1 because a unit sixth power acts trivially on cube classes. If A or B has cube-free class 1, 2 or 4, the cubic x³+y³=c has no point with nonzero, unequal absolute coordinates. The birational Weierstrass model is Y²=X³−432c². Its full rational groups have orders 3,2,1 respectively; their plane points are infinity, axis points or the equal-coordinate point. [Small group computations](small-ranks.txt)

This step leaves 56 labels on 54 pairs. For the joint refinement write the four positive factors

    L₋=f−e,  L₊=f+e,  Q₊=f²+fe+e²,  Q₋=f²−fe+e².

At p>3 they are pairwise coprime and a divisor of either quadratic factor has p≡1 mod 3, by the order of f/e modulo p. At two the quadratics are odd. At three, when both endpoints are units, the unique quadratic divisible by 3 has valuation one and its associated linear factor carries the rest. If either endpoint is a multiple of 3 all four factors are units. Allocating the full sixth-free prime powers under these rules yields 10008 distinct labeled rows over the 54 pairs. Every such row is obstructed at an explicitly recorded prime or prime power. The local test enumerates all primitive (f,e) modulo the chosen modulus up to unit sixth-power scaling, and asks whether each of the four factors is its assigned coefficient times a sixth power. [Allocation and complete local oracle](cyclotomic.py) · [Certificates](cyclotomic-results.json)

Five genuine endpoint controls, including ones with nonzero valuation at 3, test both allocation stages, recovery of the actual four factor classes, and survival at every finite test place. As a constructive check the 54 pairs were separately tested by a signed cube-root CRT lattice. The endpoint heights reached from 77,601,390,630 to 1,473,316,148,251,420 depending on the pair. [Search records](endpoint-search.json)

## Reproduction

Run in this directory with Python 3, SymPy and PARI/GP. The sibling directories supply the cited Sextic descent and the compensated edge table. The GP path is defined in build.py.

~~~sh
python build.py 280 90
python recover.py 216 5 control
python recover.py 216 5
python descend_ratios.py
python inverse.py 64
python endpoint.py 729 5
python cyclotomic.py
~~~

## Positive endpoints from actual rank jumps

On the ordinary sum-of-cubes curve X³+Y³=a⁶+b⁶ the marked point (a²,b²) is supplemented by an actual second rational point proved independent by finite Kummer characters. Taking 70 distinct rank-jump specializations, the scan used the directions iP+jQ with −22≤i≤22 and 1≤j≤22 and both choices of endpoint order. In 24 cases both rational endpoints are positive and their difference of cubes passes the selected residue and p-adic tests. The numerators range from 131 to 11122 decimal digits. For each case, a specific odd prime congruent to 3 modulo 4 has valuation of F³−E³ not divisible by six, ruling out any two rational sixth powers on the missing side. The extra points, modulus traces, rational endpoints and exact individual obstructions are recorded. [Rank certificates and endpoints](cubic-edges/construct.json) · [Obstructions](cubic-edges/remaining.json)

The distinction between these varying-prime obstructions and a finite list fixed ahead of time holds for every unequal positive rational edge. For any finite set S there are infinitely many strictly positive endpoint pairs F>E on the plus cubic for which F³−E³ is 2 times a sixth power in every Qp, p∈S. The proof uses the formal group at infinity, the Chinese remainder theorem and the real component. [Proof](finite-prime-theorem.md)
