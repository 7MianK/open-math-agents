# A pencil of genus 46 for three remaining sixth powers

Fix a positive rational residual N. On the smooth projective surface X given by x⁶+y⁶+z⁶=Nw⁶ take the slope T=(x³+y³)/z³. A positive rational point on X gives such a slope. A positive triple on an affine fibre with w≠0 recovers the three missing positive rational bases x/w, y/w, z/w. The [input list](../ternary-brauer-r8/factors.jsonl) contains 437 integers for which F=A+B and N=(F⁶−A⁶−B⁶)/42⁶. For these, multiply the three rational bases by 42 and clear all denominators in the original equality.

## An upper bound valid at every height

Put D=N/2 and assume D is neither a square nor a cube in the rationals. Each of the 437 residuals satisfies both conditions, as its factorization has a prime above 3 of valuation coprime to 6. With H(a/b)=max(|a|,|b|) for coprime integers a,b, the number of rational slopes of height at most B whose smooth projective fibre has a point over every completion of the rationals is

    O_N(B² / (log B)^(3/2)).

In particular this set has density zero. The implied constant depends on N. This gives an asymptotic upper bound for the slopes; it provides no finite cutoff for rational points.

On the chart z=1 the fibre is the degree-six cyclic cover of the elliptic cubic x³+y³=T given by w⁶=(1+x⁶+y⁶)/N. At T finite and nonzero with T² distinct from −1 and −2, put v=x³−y³. The numerator equals (v²+T²+2)/2. It has 18 distinct simple zeros: choose one of two values of v and cube roots of the two nonzero numbers (T±v)/2. Its three poles at infinity have order six. The cover is geometrically integral by a simple zero, and Riemann–Hurwitz gives 2g−2=18·5, or g=46. In characteristic p>3 the same proof applies at every prime where N, T, T²+1 and T²+2 are finite nonzero units. The smooth compactified cover has good reduction there: away from its disjoint simple branch sections it is étale, including above the three order-six poles after dividing the Kummer variable by a local uniformizer to the appropriate power. The Weil lower bound p+1−92√p is positive for p>8464.

To compute the exceptional fibres use the rational map [x:y:z:w]↦[x³+y³:z³]. The base points have z=0, (y/x)³=−1 and (x/w)⁶=D. At each of these 18 distinct points s=x³+y³ and z, in the w=1 chart, are regular parameters. The independence follows from x,y≠0 and x³≠y³ in the sextic equation. Resolving [s:z³] by three successive ordinary blowups over the base locus gives a smooth proper surface mapping to the projective line. Locally the maps are [s₁:z²], [s₂:z] and [s₃:1]. The strict transform of z=0 has multiplicity three over infinity, and the first and second exceptional curves have multiplicities two and one. The third exceptional curve maps horizontally. Thus the multiplicity-one components at infinity are indexed precisely by the base points.

The following are the fixed-component proportions over the residue field of each exceptional closed point. The two conjugate roots of a quadratic polynomial define one closed point over the rationals.

| Closed point | Multiplicity-one components and their action | Fixed-component proportion |
| --- | --- | --- |
| Infinity | Fixing a base point is equivalent to fixing a sixth root of D, since y/x=−1 is rational. The cubic splitting field of X³−D has group S₃ and unique quadratic subfield Q(√−3). The real quadratic Q(√D) is disjoint. A fixed sixth root is equivalent to both a fixed cubic root and a fixed square root. | (4/6)(1/2)=1/3 |
| T²+1=0 | The fibre has three components xy=cw², indexed by c³=−D. Each double cover of x³+y³=T is geometrically integral since xy has a simple zero. Over Q(i) the cubic splitting group is still S₃. | 4/6=2/3 |
| T²+2=0 | Two components satisfy x³−y³=±√(2N)w³. Each cubic cover is geometrically integral since x³−y³ has a simple zero. The positive nonsquare 2N stays nonsquare over Q(√−2). | 1/2 |
| T=0 | The component y=−x gives the smooth plane sextic 2x⁶+z⁶=Nw⁶, with multiplicity one. | 1 |

All other fibres have a multiplicity-one geometrically integral component as above. The discriminant invariant is therefore (1−1/3)+(1−2/3)+(1−1/2)=3/2. The displayed counting bound follows directly from Theorem 1.2 of Loughran and Smeets. [Fibrations with few rational points](https://arxiv.org/abs/1511.08027)

## Moving-prime and ramified-prime tests

For p∤6N and reduced T=a/b, each of the following is necessary. The square and cube tests on units can be made in the residue field.

* If v_p(b) is not divisible by three, D must be a sixth power modulo p. In primitive projective coordinates z vanishes modulo p. If x³+y³ is nonzero modulo p then the pole order is a multiple of three. Otherwise x,y,w are units and reduction gives 2x⁶=Nw⁶.
* If v_p(a²+b²) is not divisible by three then D must be a cube. Indeed, with X=x/z, Y=y/z, W=w/z, we have T²+1=2(XY)³+N W⁶. Over a noncube, the terms of equal valuation cannot cancel; the valuation is a multiple of three.
* If v_p(a²+2b²) is odd then 2N must be a square. The identity T²+2=2N W⁶−(X³−Y³)² gives an even valuation if 2N is a nonsquare unit.

There is also an exact finite-field count independent of the varying numerator and denominator. At a prime p>3 with v_p(N) nonzero modulo six, normalize the minimum valuation of x,y,z to zero. Then the reduction satisfies the smooth Fermat sextic C: x⁶+y⁶+z⁶=0. Indeed the valuation on the right after normalization is nonnegative, and cannot be zero. The slope map to the projective line is defined everywhere on C; z=0 and x³+y³=0 on C would imply 2x⁶=0. Conversely each point of C lifts to a local point of the surface by a unit derivative and Hensel's lemma, after removing powers of p⁶ from N. This identifies exactly the possible projective reductions of the slope at p.

Write h=gcd(3,p−1), H=# {r:r⁶=−1}, and J=# {r:2r⁶=−1}. The number of allowed finite slopes is

    ((#C − 3H + 2hH)/h² + J/h)/2.

The infinite slope also occurs exactly when H>0. In the chart z=1, the two cubes u=x³ and v=y³ satisfy u²+v²=−1. Their sum determines their unordered pair. There are #C−3H affine points with both coordinates nonzero, h² above every ordered pair of nonzero cubes, and H/h ordered pairs per zero-coordinate choice. The diagonal contributes J/h fixed points of the transposition. This proves the formula including its exceptional terms.

The Jacobian of C is isogenous over Q to E(−4)³ × E(−1)⁶ × E(−432), where E(k): Y²=X³+k. For E(−1) use X=−x², Y=y³ and all coordinate permutations. For E(−4) put U=xy, V=x⁶−y⁶, hence V²=1−4U⁶. Set X=1/U², Y=V/U³ and use all three choices of omitted coordinate. For E(−432) square all the projective coordinates to map onto the Fermat cubic, with this Weierstrass model. The ten pullbacks of invariant differentials have distinct characters under diagonal sixth-root scalings. In the order (x,y,z) they are the six permutations of (2,3,1), the three of (1,1,4), and (2,2,2). These are all the differentials of the genus-ten plane sextic, so the product map on Jacobians is an isogeny. Consequently #C is p+1 minus the sum of the ten elliptic traces with multiplicities, at all p>3. [Trace computation](traces.gp) · [Independent direct finite counts through p<1000](masks.py)

Primitive rational slopes equidistribute in the product of the finite projective lines at any fixed set of primes, by the Chinese remainder theorem and primitive lattice point counting. We multiply the exact fractions of permitted classes at the indicated ramified primes. For the first N their product is 6516691/225911920 (about 2.885%). The median across the 437 residuals is about 0.0774%. The strongest of these finite-prime sieves leaves a fraction about 5.865×10⁻⁸. The moving-prime conditions yield density zero even after any fixed set of tests. [All 437 fractions](density.jsonl) · [Summary](density-summary.json)

## Finite-height tests and positive controls

The [companion local/class-group computation](../r9-slope-obstruction/README.md) enumerates the genus-two necessary condition. At H≤100 exactly 24,974 of the 2,660,456 seed/slope pairs (including T=0) are locally soluble on that quotient. Our primitive projective tests on both equations eliminate every positive survivor. In particular the first seed's two locally surviving quotients at H≤30, T=21/8 and 24/13, both fail at 103 on the full fibre. The possible unordered cube values modulo 103 are {79,91} and {31,58}, respectively, and each pair fails the cube test. [Primitive congruence implementation](coupled.py) · [Counts after each test](coupled-100.json)

For the first seed the entire positive box H≤100,000 has no rational solution, at any scale. The direct projective tests at moduli up to 499 leave 235 coprime slopes. The remaining ramified primes exclude 174, a denominator prime excludes 58 and a prime dividing a²+b² excludes three. The binary supports optional prefiltered denominators; no denominator prefilter was used for this 100,000 bound. [All residual exclusions](first-100000.jsonl) · [Initial tables](first_tables.py) · [C++ enumeration](first_search.cpp) · [Second sieve](first_refine.py)

## Exactly twenty everywhere locally soluble fibres through height one million; all lack rational points

For N=131944506981915861938433, the complete positive box H≤1,000,000 contains 607,927,104,783 distinct fractions. A denominator prime-power test is followed by the projective congruence sieve. This leaves 2,562 fractions. Further ramified and moving-prime tests and two good-prime obstructions leave 112. Exact local tests at 2, 3 and 7 exclude 92 more. The remaining twenty pass at **every** place. The smallest by height is 159152/90641. For each, the positive real locus is nonempty: take x=y=(T/2)^(1/3), z=1 and the positive sixth root for w. [All 2,562 decisions](first-1m.jsonl) · [Wild places](../r9-slope-wild/README.md) · [Full independent box and local audit](../r9-slope-audit/README.md)

For these twenty slopes the JSON certificates with names beginning `everywhere-` contain 21,261 individual local checks. They cover all primes through 8464 and all prime divisors of 6Nab(a²+b²)(a²+2b²). At every other prime the two equations in projective 3-space form a smooth complete intersection of degrees 3 and 6. Indeed at a point with w≠0 the two gradients are independent, since the cubic in the other three variables is smooth. At w=0, a dependency forces either T²=−1 or T²=−2 when z≠0, by the critical points of the covering polynomial. The case z=w=0 is impossible at p>3. Smooth complete intersections here are geometrically connected, and adjunction gives genus 46, so Weil and Hensel finish the local calculation.

The local checks give an explicit point or a smooth lift. In the chart z=1, rational X=r/d works if T−X³ is a local cube and (1+X⁶+(T−X³)²)/N a local sixth power. A `section` records that D is a local sixth power, giving x=−y, z=0. For `at-w-zero`, set h=T d³ and work with z=d, w=0. The two cubes sum to h and have difference a square root of −h²−2d⁶. A square root exists by the recorded valuation and residue, and the two indicated unit cube residues lift over Q_p. If their difference is zero modulo p, both cubes have the same nonzero residue and either square root works. The `simple` certificate uses a simple point of the coupled equations at p dividing N. Local smoothness permits perturbation away from zero coordinates. [Generator and checker](everywhere.py) · [Independently constructed verifier](../r9-slope-audit/global_check.py)

**Every one of these twenty curves violates the Hasse principle.** On the first genus-two quotient put m=b(X³−Y³), C=a²+2b² and L=2Nb². Then m²+C=L W⁶. In Q(√−C), possible classes of m+√−C modulo cubes form a finite list. Factoring at the primes dividing 6LC and computing certified ideal class groups gives 770 element classes in all. Local cube-character values on the coupled curve eliminate all classes. One slope has an empty initial list. Seventeen more fail at good primes through 331. Two need the ramified prime 103. Since D is not a rational sixth power, the smooth projective fibres have no rational point at z=0, and there is no real point with w=0. Hence the conclusion covers their entire projective models. Apart from this descent, a separate computation on the Fermat elliptic quotients uses Mordell–Weil rank bounds and 2-Selmer localization. [Quadratic-field descent](../r9-survivor-genus2/README.md) · [Independent class and residue audit](../r9-descent-audit/README.md) · [Elliptic quotient certificates](../r9-survivor-points/README.md)

This proves that any positive rational point on the first surface must have max(a,b)>1,000,000 for T=a/b. It excludes all scales of all slopes in this box; it leaves the rational point problem on the surface open. A second hyperelliptic quotient is available for future searches. Put u=X³ and R=W/X. Then ((1+T²)/u−T)²=N(1+T²)R⁶−(T²+2). The corresponding Mordell equation has coefficient −N²(a²+b²)²(a²+2b²) on an integral model. The two projection identities and the construction of an original witness from positive homogeneous coordinates are recorded in [Lean](Pencil.lean).

To reproduce the positive box, run from this directory with Python 3, SymPy, a C++17 compiler, and PARI/GP:

~~~sh
python masks.py --gp gp
python ../r9-slope-obstruction/local.py 100
python coupled.py 100 > coupled-100.json
python first_tables.py > /tmp/first-sextic-tables
c++ -O3 -std=c++17 first_search.cpp -o /tmp/first-sextic-search
/tmp/first-sextic-search 100000 < /tmp/first-sextic-tables > /tmp/first-sextic-100k
python first_refine.py /tmp/first-sextic-100k first-100000.jsonl
python denominators.py 1000000 /tmp/first-sextic-denominators
/tmp/first-sextic-search 1000000 /tmp/first-sextic-denominators < /tmp/first-sextic-tables > /tmp/first-sextic-1m
python first_refine.py /tmp/first-sextic-1m first-1m.jsonl
python everywhere.py
~~~

The independent elliptic calculation eliminates all twenty with a single method using elliptic 2-Selmer classes, including a ramified-place test in its last case. The quadratic-field method also gives a short explicit cubic-field certificate for the slope 481417/688744. [Elliptic calculation](../r9-survivor-points/README.md) · [Cubic field certificate](../r9-survivor-genus2/cubic_field.py)
