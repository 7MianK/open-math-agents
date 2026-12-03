# Three sixth powers on 437 spheres

The input is the 437 rows `[F,A,B,N]` in [five-million.json](../two-linear/five-million.json). Each row satisfies $F=A+B$ and $F^6-A^6-B^6=42^6N$. A positive rational solution $u^6+v^6+w^6=N$ would give a five-to-one sextic identity after clearing denominators.

For 396 rows a particular positive integer $t$ was found such that $M=N-t^6$ passes the complete local tests for $v^6+w^6=M$. For these 396 specified fibres, a rational solution must have a denominator divisible by at least two distinct primes, or by a prime greater than 1000. A second criterion excludes arbitrary products of certain primes, for example **every** denominator $54377^h224041^k$ with $h,k\ge 0$. The remaining denominators, and other choices of $t$, remain open. The proof and finite certificates follow.

## The circle and all powers of a denominator prime

Set $Z=v^3+iw^3$. In the Gaussian integers this gives $Z\bar Z=M$. At any prime $\ell\equiv 3\pmod{4}$, the valuation of the norm is twice the Gaussian valuation, so $Z$ is integral there. The same conclusion holds at the unique prime above 2, whose norm valuation equals the valuation of $Z$ at that Gaussian prime. Thus every prime in the reduced common denominator of $v,w$ splits as $\ell=\pi\bar\pi$.

Let $S$ be its finite set of split primes. For each $\ell\in S$, the valuations of $Z$ at $\pi,\bar\pi$ add to the nonnegative integer $v_\ell(M)$. Multiplication by $(\pi/\bar\pi)^k$ adds $k$ to one valuation and subtracts it from the other. This makes both nonnegative for a suitable $k$, independently at each prime. Consequently every solution has the form
$$
 Z=Z_0\prod_{\ell\in S}(\pi_\ell/\bar\pi_\ell)^{k_\ell},\qquad Z_0\in\mathbb Z[i],\quad Z_0\bar Z_0=M.
$$
This argument also applies at primes dividing $M$. Multiplication by a Gaussian unit or conjugation preserves the signed cube-coordinate test, so integral seeds are enumerated up to signs and interchange.

[circles.json](circles.json) gives all 823 integral seeds for the 396 fibres and their complete norm factorizations. [audit.py](audit.py) checks the norms, distinctness, and Jacobi's sum-of-two-squares count $r_2(M)=4\prod_{p\equiv 1\ (4)}(v_p(M)+1)$. PARI/GP's proof-mode `isprime` checks all 404 distinct prime factors. The criterion selecting the fibres uses the complete local test in [search.py](../linear-seeds/search.py). At odd inert primes above 400 outside the norm the unit equation has a nonsingular point by the Weil bound for the smooth degree-six projective curve, which has genus ten and no points at infinity at those primes. At odd split primes the two sixth powers cancel at a smooth point at infinity and lift over the local field.

For each of the 80 split primes $\ell\le 1000$, write $\pi=a+ib$. Multiplication by $\pi/\bar\pi$ rotates the last two coordinates of $(t^3,\Re Z_0,\Im Z_0)$. At an auxiliary prime $p\equiv 1\pmod{3}$, $p\nmid\ell$, this rotation is invertible and periodic. Keep every exponent class for which both resulting coordinates are cubes modulo $p$, including zero. Intersect the classes from the primes listed in each certificate. All 65,840 intersections are empty. This excludes **every** signed exponent on **every** seed for each of these 80 denominator primes, including exponent zero. [circle-orbits.json](circle-orbits.json) contains the finite prime lists. The independent audit advances each reduced point directly and lifts the allowed classes to their least common period.

## A denominator criterion with several primes and no size bound

For every one of the 823 integral seeds, at least one of $p=13,37,229$ has a coordinate which is a cubic nonresidue modulo $p$. This is checked directly in [audit.py](audit.py). Let $\ell=a^2+b^2$ be a split rational prime satisfying
$$
 110149=13\cdot37\cdot229\quad\mid\quad ab(a^2-b^2).
$$
For each of the three primes $p$, the denominator $\ell$ is invertible modulo $p$. Indeed, if it vanished, $a,b$ would be units modulo $p$ with $a^2=-b^2$, incompatible with the divisibility condition. The Gaussian rotation has coefficients $(a^2-b^2)/\ell$ and $2ab/\ell$. One coefficient is zero and the other is $1$ or $-1$, since the coefficients' squares sum to one. Thus the rotation acts by a signed permutation of the two coordinates at each of these primes. Any product of integer powers of such rotations preserves the existence of a noncube coordinate at the prime witnessing it for the initial seed. It follows that a solution on any of the selected 396 fibres must contain at least one denominator prime **failing** the displayed divisibility test. The criterion is independent of the ordering and signs in the decomposition $\ell=a^2+b^2$.

For example $54377=44^2+229^2$ and $224041=200^2+429^2$ both pass the divisibility condition. The certificate verifies their primality and their decompositions. The product criterion excludes any number of distinct qualifying primes and all their exponents.

## Reversible sphere search on all 437 targets

[basepoints.json](basepoints.json) provides an integral point $P$ with a cube as its first coordinate on every sphere $P\cdot P=N$. A primitive integral direction $n$, with its first nonzero entry positive, determines a rational point
$$
 Y=P-\frac{2(P\cdot n)}{n\cdot n}n .
$$
Every $Y\ne P$ on the rational sphere determines its unique primitive direction from the line through $P,Y$. Reflection is an involution. For $Q=n\cdot n$ the reduced common denominator of the *coordinates* is $\delta=Q/\gcd(Q,2P\cdot n)$, by primitivity. A triple of nonzero rational cubes occurs exactly when $\delta=d^3$ and all three integer coordinates of $\delta Y$ are nonzero signed cubes. The heights in this search bound directions, not all root denominators.

[chords.cpp](chords.cpp) tested all 598,465 directions with $\|n\|_\infty\le56$ on every sphere, or 261,529,205 point-direction pairs. Of the 1,093,653 pairs passing the cube-denominator test, 895,153 had $d>1$, with maximum 19. No exact three-cube point occurred. Cube roots are checked by integer multiplication, and 128-bit products are protected by a checked input magnitude bound.

The [quaternion certificates](orbits.json) also exclude every integer power of 24 specified rational rotations on each of the 437 base points, a total of 10,488 complete orbits. These have unbounded rational denominators. In fact, the rotation $R(q):P\mapsto qP\bar q/\|q\|^2$ with $q=(a,b,c,d)$ has $2\cos\theta=4a^2/\|q\|^2-2$, a noninteger rational for each listed prime norm. A finite-order rotation would give an algebraic integer, hence an integer. No base point lies on a listed axis, as checked during generation. Both the chord search and these 24 orbit families leave other rational sphere points open.

## Reproduction

Run from this directory with Python 3, SymPy, a C++17 compiler, and PARI/GP. The audit uses exact integer computations and follows individual point orbits independently of the generator's matrix powers.

```sh
python basepoints.py
c++ -O3 -std=c++17 chords.cpp -o /tmp/r8-chords
python -c 'import json; print("\n".join(" ".join(map(str,r["P"])) for r in json.load(open("basepoints.json"))))' | /tmp/r8-chords 56
python rotations.py
python circles.py
python controls.py
python audit.py --gp /path/to/gp
```

[controls.json](controls.json) records two planted solutions. The C++ chord search recovered the point with reduced root denominator 5 in direction $(11,2,0)$. The orbit sieve retained the exact signed exponent 36 of the quaternion $(2,1,0,0)$, whose planted point has reduced root denominator $5^{12}=244140625$. Both equalities are checked using rational arithmetic. [audit.json](audit.json) records the independent certificate and factorization checks.
