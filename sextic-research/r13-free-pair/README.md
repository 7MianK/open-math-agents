# Completing three fixed bases by two arbitrary rational sixth powers

Suppose five positive integers satisfy the five-to-one sextic equation. Choose any three bases $A,B,C$ and divide these and the right-hand base $F$ by their joint gcd. **The normalized $F$ exceeds 3,000 for every choice of triple.** At each prime 2, 3, 7 there is a unique exceptional summand that is a unit in the primitive integer solution. **The normalized $F$ exceeds 65,000 for every triple containing all three exceptions.** At least one such triple always exists. The two missing bases can have arbitrary rational denominators after this normalization. No additive or progression relation is imposed.

| Remaining primitive target rows | Every triple, through 3,000 | Triple containing all exceptions, through 65,000 |
|---|---:|---:|
| Positivity, primitivity, exceptional-base congruences | 17,490,142 | 64,208,582 |
| Small-prime screens | 556,729 | 48,861 |
| Everywhere locally soluble | 305,106 | 27,915 |
| Gaussian sixth-power descent | 36,604 | 3,559 |
| Coprime rational-factor descent | 969 | 75 |
| Joint Gaussian and Eisenstein necessary conditions | 0 | 0 |

The search ranges overlap. Their lists of locally soluble sixth-power-free coefficients are disjoint, giving 333,009 distinct curves in total. The first contains **305,094 distinct sixth-power-free coefficients** producing smooth projective plane sextics with local points everywhere and no rational point. The second contains 27,915 distinct coefficients. Neither list contains the exceptional classes 1 or 2. Real points at infinity are impossible, and a rational zero coordinate would require sixth-free class 1. [Computed counts](statistics.json) · [Independent enumeration and late certificates](audit/README.md) · [Separate rank criterion for positive pairs](rank.md)

## Normalization and local tests

Write the unbounded missing pair as $s(u,v)$ for coprime positive integers $u,v$ and positive rational $s$. The valuations of $u^6+v^6$ are at most one at 2 and zero at 3 and 7. As the residual is integral, $s$ is integral at these primes. Unit sixth powers equal 1 modulo 8, 9 and 7 respectively. Primitivity of the normalized quadruple forces $F$ to be a unit and exactly one of the five bases to be a unit at each prime. Whenever $A,B,C$ contain that unit, its sixth power equals $F^6$ modulo $p^6$, and the other two named bases are multiples of $p$. For primes whose unit belongs to the free pair, all three named bases are multiples of $p$.

Let $P$ be the product of the primes whose exception lies in the named triple. Test $n=(F^6-A^6-B^6-C^6)/P^6$, a positive integer. Strip sixth powers to write $n=Nh^6$ with $N$ sixth-power free. A positive rational representation is equivalent to primitive $u,v$ with $u^6+v^6=Nw^6$ for an integer $w>0$ (use the valuations and the sixth-power-free property). This also gives the inverse scale $Ph/w$.

At primes $p\equiv1\pmod4$, the polynomial $T^6+1$ has a simple root modulo $p$ and Hensel lifting gives an affine local point. At $p\equiv3\pmod4$ a primitive binary sum is a unit, so the exponent of $p$ in $n$ must be divisible by six. At 2 the valuation modulo six is 0 or 1; the corresponding unit conditions are 1 modulo 8 or 1 modulo 4. At 3 the allowed units are 1 and 2 modulo 9. In both cases the unit sixth powers form $1+8\mathbb Z_2$ or $1+9\mathbb Z_3$. At other nonsplit primes below 400 test all primitive residues; Hensel lifts them. For good primes above 400 the smooth genus-ten plane curve has at least $p+1-20\sqrt p>0$ points. Factoring and certifying all primes checks the bad-prime support without a cutoff. [Independent local calculations](audit/finite.txt)

## Global descents

1. The Gaussian norm of $u^3+iv^3$ is $Nw^6$. Primitivity prevents conjugate common factors away from $1+i$. At each split prime dividing $N$ allocate its entire exponent to one of the conjugates. At 2 use the unique possible ramified factor. Gaussian unique factorization gives $u^3+iv^3=\epsilon\alpha z^6$ for one listed $\alpha$. Gaussian units permute and change signs of the two coefficients, preserving cubes. At each test modulus run both primitive projective charts for $z$; rational unit scaling contributes a sixth power. The generator is primitive since a rational prime factor would divide both $u$ and $v$. At a split prime $p\mid N$ with $p\equiv1\pmod {12}$ the nonzero component of $\alpha$ divided by 2 must be a cube mod $p$. These tests are necessary. [Gaussian descent](descent.py)
2. Factor the norm as $L D$, where $L=u^2+v^2$, $D=u^4-u^2v^2+v^4$. The two factors are coprime, and a prime in $D$ is 1 modulo 12 by the order of $u/v$. Write $L=A a^6,D=B b^6$ with $AB=N$. The only distinct primitive positive pairs have nonsquare $D$, as proved in [the quartic argument](rank.md). At an odd prime dividing $A$ one needs $3B$ square. At a prime dividing $B$, one needs $A(3+\sqrt{-3})/2$ square; the two conjugate choices have the same squareclass since their product is 3 and $p\equiv1\pmod {12}$. Test both factor equations simultaneously on primitive pairs, retaining units modulo cubes for the scale. [Factor descent](split.py)
3. In the Gaussian integers, $u+iv=\epsilon\alpha z^6$ with allocations from $A$. Require the resulting quartic in $u,v$ to be a $B$-multiple of a sixth power. In the Eisenstein integers, $u^2+\omega v^2=\beta t^6$ with allocations from $B$, including all six units. Primitivity prevents common conjugate factors; the only ramified prime 3 does not divide $D$. Require both coefficients to be squares and their sum an $A$-multiple of a sixth power. The rational unit removed in each projective chart is itself raised to the sixth power, so it preserves each test. If all representatives on either side fail, exclude this factor assignment. [Joint tests](joint.py) · [Actual descent labels of known positive pairs](control-labels.txt)

Only a bounded family of target quadruples is excluded. A solution with a larger normalized right-hand base is still possible. The separate [rank argument](rank.md) applies at every height.

## Reproduction

Run `python3 replay.py --gp /path/to/gp` in a writable checkout, with Python 3, SymPy, C++17 and PARI/GP. It recreates intermediate tables and verifies the recorded totals. The audit directory contains a separate enumerator and certificate checks. The [Lean file](RankMaps.lean) verifies the two elliptic maps and their squareclass identities in the project's Lean environment. The full arithmetic descent and Mordell–Weil arguments are given above and in rank.md.
