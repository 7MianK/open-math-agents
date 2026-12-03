# A sixth-power descent for ternary arithmetic progressions

Write $H(d,z)=(z-d)^6+z^6+(z+d)^6$. For 3,821 prescribed positive sixth-power-free integers $N$, the genus-ten plane sextic $H(d,z)=Nt^6$ has a point over every completion of the rationals. An ideal-class descent rules out rational points on 3,817 of these curves. The four remaining zero-based row indices in `targets.tsv` are 45, 1446, 2893 and 3130. A separate computation on the two elliptic quotients excludes the latter three. The standalone verifier here establishes the four-curve result independently of that computation.

On row 45, a progression with primitive common difference and center, $0<d<z$ and $\gcd(d,z)=1$, must satisfy

$$z>4\,573\,524\,038\,138\,634\,296\,634\,527.$$

For this remaining curve we exhibit a specific genus-109 covering with points over every completion. Its rational solubility remains open. The 3,821 rows are the surviving targets of the earlier exhaustive arithmetic-progression search with normalized complementary largest base at most 100,000. Each row stores $F,A,B,N$ and satisfies $F^6-A^6-B^6=21^6 c^6N$ for a positive integer $c$. A rational source with $0<d<z$ would recover an original five-to-one equality using relative scale $21c/t$. The count in this directory applies to these rows.

## The source and its plane cubic

Set $f(X)=X^3+30X^2+60X+12$, let $\theta$ be a root, and write $K=\mathbf Q(\theta)$. Then

$$\operatorname{Norm}(2d^2-\theta z^2)=4H(d,z).$$

With $C=4N$ the unrestricted genus-one cubic is $\operatorname{Norm}(M-\theta B)=CV^3$. The substitution $(M,B,V)=(2d^2,z^2,t^2)$ gives a morphism from the sextic. For $\gcd(d,z)=1$ the content of $(2d^2,z^2)$ is $\delta=2$ when $z$ is even and $1$ otherwise. The valuations of $H$ at 2 are exactly 1 in the first case and 0 in the second, by direct reduction modulo 8. Thus $\delta$ is determined by the parity of $N$. Put $\alpha=(2d^2-\theta z^2)/\delta$. Its norm is $(4N/\delta^3)t^6$.

The discriminant of $2X^6+30X^4+30X^2+3$ is $-2^{11}3^7 3391^2$. At all primes through 400 and at 3391, `els.py` checks a simple root or a value agreeing with $N$ up to a local sixth power. At 2 and 3 it checks the valuation modulo six and the unit modulo 8 or 9 respectively. It also verifies simple residue roots at every larger prime required by the support of the inputs, using certified primality and direct substitution. At other larger primes good reduction and $p+1-20\sqrt p>0$ give a Hensel-liftable residue point. The real curve has a point because $N>0$ and $H>0$. All 3,821 pass.

## Cubic and sixth-power classes

PARI certifies that $K$ is totally real of discriminant 366228, that $[\mathcal O_K:\mathbf Z[\theta]]=2$, and that the ideal class group is cyclic of order 2. Both 2 and 3 are totally ramified. There are two independent fundamental units and roots of unity $\{1,-1\}$. The verifier invokes full `bnfcertify`. For primitive $M,B$, a prime ideal factor of $M-\theta B$ over an odd rational prime $p$ must lie over the unique residual linear factor $X-M/B$. This follows from $p$ being prime to the index. At 2 there is only one prime ideal. Consequently the norm determines the ideal valuations modulo three or six up to choosing a single degree-one prime over every rational prime for which the norm exponent is nonzero modulo that order.

For the plane cubic, generators of the fourth powers of the support primes represent generators of their desired cube classes, as $4\equiv1\pmod3$. All residual unit exponents range over $\mathbf Z/3$. The unit residues of $M-\theta B$ at the other primes over a chosen $p$ are those of $B(M/B-\theta)$. Applying the resulting tests leaves 2,077 plane cubics. The other 1,744 have no rational point although all have local points. The projective infinity chart is included. Next specialize to $M/B=2(d/z)^2$ and the sixth-power source norm, test the allowed roots at support primes, wild unit classes at 3 and projective directions at the small good primes. This leaves 636 source curves.

For sixth powers construct each possible ideal $I$ of minimal nonnegative valuations modulo six. A solution would have $(\alpha)=I J^6$. The class group has exponent two, hence $I$ must be principal. Let $a$ generate $I$, choose a nonprincipal prime $P$ outside the primes being tested, and choose $v$ with $(v)=P^2$. Every possible sixth-power class of $\alpha$ is represented by

$$a\,u_1^i u_2^j v^{3k}(-1)^e,\quad 0\le i,j<6,\quad 0\le k,e<2.$$

Indeed $J$ is either principal or $P$ times a principal ideal. The factor $v^{3k}$ accounts for the latter possibility. Since all three conjugates of $\theta$ are negative, $\alpha$ is totally positive. Each tested generator must therefore have positive sign in every embedding.

For a good odd prime $p$, enumerate the projective $d:z$ directions on $H(d,z)\in N\mathbf F_p^6$, including infinity. At every residue factor, compare the nonzero reductions of the class with $(2d^2-\theta z^2)/\delta$, modulo sixth powers. The projective rescaling enters all components as a **common rational square**. In directions where a component vanishes, omit its unit comparison. At odd unramified support primes we also require precisely the prescribed vanishing component and the same scalar for the others. At 2 and 3 divide both sides by the corresponding uniformizer power and compare their classes in the residue unit group modulo $(p^4)$. Projectively one coordinate is a local unit, and the scaling is again a rational square. The primitive representatives modulo $2^6$ or $3^5$ suffice because the denominators and uniformizer normalization lose at most five prime-ideal digits at 2 and one at 3. The code enumerates both charts. At 3 the norm valuation is 0 or 1, as follows by counting unit sixth powers modulo 9. The resulting bounds are

| Conditions imposed | Remaining rows |
|---|---:|
| Cubic ideal classes on the plane cubic | 2,077 |
| Square coordinates and sixth-power norm on the source | 636 |
| Full sixth classes, real and wild tests, good primes through 101 and support | 27 |
| Additional good primes through 307 | 4 |

Seven planted progressions cover both parities and include two large nonintegral scales. The control verifier retains the actual cubic class by independent valuations and unit characters. For the sixth-power check it extracts the exact sixth root in $K$ of the ratio of the planted element to its matching representative and verifies that precisely one global class matches.

## Height of the center for row 45

Here $(F,A,B)=(33827,19490,3906)$ and $N=740945129\cdot22713910537=16829761372931924273$. All six surviving classes give exactly the same allowed projective directions at every good prime through 1500 and at the two support primes. Modulo 5 the only direction is infinity, so $5\mid z$. Write $z=5b$.

For the 16 selected primes with finite directions, `lattice.py` forms all congruences $d\equiv r b\pmod M$. The product is

$$M=8366848850972768008127073674609350222590141925547.$$

There are 32,768,000 CRT residues. For $Z=\lfloor\sqrt{(5M-1)/2}\rfloor$, one has $2Z\lfloor Z/5\rfloor<M$. Whenever $0<d<5b\le Z$, $d\equiv rb\pmod M$, write $rb-d=kM$. Then $|r/M-k/b|=d/(Mb)<1/(2b^2)$, so the reduced $k/b$ is a continued-fraction convergent. Here $b$ is coprime to $M$ because the prescribed directions are finite, and $\gcd(d,b)=1$ implies $\gcd(k,b)=1$. The Euclidean remainder recurrence checks the first remainder at most $Z$. For every later candidate, the determinant relation between successive rows forces the next denominator to exceed $Z/5$ whenever the preceding remainder is at most $Z$ and its denominator is at most $Z/5$. If the latter bound already fails, the denominators can only increase.

The complete search finds 4,979,215 positive candidates in the triangle and 3,130,433 primitive ones. All fail at least one of the remaining source-direction tests. A planted source at $(d,z)=(33333333333336780770446,100000000000000000000005)$ with relative denominator 43 is recovered by exact sixth-root extraction.

## A locally soluble genus-109 covering

For row 45 set

$$\gamma=11551489899071508\theta^2+343943789306256911\theta+615647778528778658.$$

It is totally positive of norm $4N$. On the source above take the normalization of the projective covering defined generically by

$$\gamma t^2\beta^6=(2d^2-\theta z^2)\operatorname{Norm}(\beta)^2,\qquad [\beta]\in\mathbf P(K).$$

The equality is an equality in the three-dimensional cubic algebra. For the geometry, work over an algebraic closure and let $w_i^6=(2r^2-\theta_i)/\gamma_i$, where $r=d/z$ and $i$ runs over the three embeddings. The three sixth-power classes are independent because each quadratic has two simple roots disjoint from the zeros of the other two. The compositum over the $r$-line has group $(\mathbf Z/6)^3$. Fix the product $t/z=\prod_i w_i$ and the projective ratios $[w_1:w_2:w_3]$. Their common stabilizer is the diagonal group of order three. These functions give precisely the chosen component of the displayed equations. Indeed, on affine geometric nonzero coordinates their ratios fix the projective coordinates, and the product fixes the source sign. Equivalently, the sextic equations without the displayed norm constraint have further cube-root-of-unity choices, and the displayed equality selects the one where their scalar is the square of the norm divided by $t^2$.

Consequently this covering is geometrically integral and has degree 72 over the $r$-line and degree 12 over the genus-ten source. Over each of the six finite branch points it has index six. At infinity its inertia in the full compositum is the diagonal group of order three, which acts trivially on this covering. Riemann–Hurwitz gives $2g-2=72(-2+6\cdot5/6)=216$, or $g=109$. The covering of the source is unramified.

At primes outside $6N\operatorname{disc}(K)$ the same construction is tame, the six branch sections remain disjoint after an unramified extension, and all leading coefficients and twist constants are units. Normalizing gives smooth proper reduction with the same geometric genus. One can check smoothness locally using a uniformizer at a single finite branch section; at infinity the common diagonal inertia disappears on taking the indicated quotient. Thus $p>47524=218^2$ suffices for a point by the Weil bound.

For 4,892 of the smaller primes, `local-109.jsonl` supplies $(r,h)$ such that $(2r^2-\theta)/(\gamma h^2)$ is a sixth power in every residue component, with all components units. The entry $r=-1$ denotes the projective direction $(d,z)=(1,0)$ and numerator $2$. The pure Python verifier checks the complete prime list, computes the linear factors collectively by $\gcd(f,X^p-X)$ and checks the power characters in the complementary degree. Hensel lifts each sixth root. Setting $t=h\operatorname{Norm}(\beta)$ gives a point of the displayed covering.

The places 2 and 3 both admit $d=z=h=1$. The verifier checks the relevant normalized unit in the subgroup of sixth powers modulo $(p^4)$ in the maximal order. The local ramification index is three. A unit congruent to 1 modulo $(p^4)$ is a sixth power there by the strong Hensel inequality $v(1-u)>2v(6)$. At 3391 take $d/z=4$, $h=1$ and use the unit test at both primes.

At the remaining four small primes and the two large support primes the table gives a simple root direction $r$ and a gauge $h$. In one degree-one unramified component $2r^2-\theta$ vanishes, with $4r$ a unit. In every other component $(2r^2-\theta)/(\gamma h^2)$ is a unit sixth power. The verifier checks these statements and the valuation of $\gamma$ in the matching component. Vary $r$ in its residue ball until the matching numerator equals $\gamma h^2p^6$, by Hensel. The companion components retain their sixth-power unit class. This provides an actual local point in the dense nonbranch chart.

| $p$ | $r$ | $h$ |
|---:|---:|---:|
| 17 | 2 | 1 |
| 19 | 3 | 1 |
| 43 | 2 | 1 |
| 313 | 27 | 100 |
| 740945129 | 187871967 | 1 |
| 22713910537 | 7210741453 | 49 |

All real components of $2r^2-\theta$ and $\gamma$ are positive, so real sixth roots exist. The covering therefore has points at every completion. This proves that local tests on this particular covering leave the candidate open.

## Reproduction

The verifier requires Python 3, SymPy and PARI/GP 2.17.2. For the height search it also requires a C++17 compiler, GMP and its C++ bindings. The default runs all stages and stores temporary files under the system temporary directory. Each named stage can also be verified independently.

~~~sh
python check.py --gp /path/to/gp all
python check.py --gp /path/to/gp classes
python check.py --gp /path/to/gp controls
python check.py --gp /path/to/gp height
python check.py --gp /path/to/gp cover
python check.py --gp /path/to/gp local
~~~
