# A height bound in the Pythagorean case

Suppose two of the five summand bases are $A,B$ and satisfy $A^2+B^2=F^2$, where $F$ is the right-hand base of the sextic equation. Divide the remaining three bases by their own common gcd. **At least one of these three reduced bases must exceed 30,000.** The sizes of the triangle and of the common gcd are unrestricted.

Expanding $(A^2+B^2)^3$ gives $F^6-A^6-B^6=3(ABF)^2$. Consequently the primitive three-base shape $(c,d,e)$ must satisfy $c^6+d^6+e^6=3H^2$, with integer $H>0$. The [independent enumerations](../pythagorean-k3/README.md) yield precisely 23 such shapes through 30,000. A compatible rational triangle exists for a shape exactly when the product of its three sides is $H$ times a nonzero rational cube.

Write a primitive integer right triangle as $(m^2-n^2,2mn,m^2+n^2)$ with coprime $m>n>0$ of opposite parity. Its product is $2mn(m-n)(m+n)(m^2+n^2)$. The five factors after the 2 are pairwise coprime. Each prime power of the cube-free part of $H$ must belong to a single factor, with an adjustment for the extra factor of 2 in the product. The 23 values of $H$ yield 1,768 assignments. Inspection at ramified primes leaves 266. Enumerating at small prime powers leaves 46, two for each shape. See the [factor and sieve details](audit/argument.md) and [independently reproduced counts](audit/results.txt).

In every remaining assignment, $m-n$, $m+n$, and the odd member of $m,n$ must all be cubes. If the odd member is $m$, then $m-n,m,m+n$ are cubes in arithmetic progression. If it is $n$, use $n-m,n,n+m$, allowing a negative first term. Both progressions have nonzero middle and nonzero difference. The [classical rational cube progression theorem](progression/README.md) excludes both. The proof includes a two-isogeny descent and independent PARI computations. Lean checks arithmetic parts of this descent.

## A divisibility condition at every height

Normalize the triangle to primitive sides $a,b,f$ and write $P=abf$. Its cube class equals that of $H$. In a primitive three-base shape, $2,3,7$ divide none of $c,d,e$ or $H$. Modulo 7 this gives $H^2=1$. The even triangle leg is divisible by 2, and one leg is divisible by 3 by the square residues. One leg must also be divisible by 7. Indeed, if both legs were 7-units, reducing $a^2+b^2=f^2$ modulo 7 forces $a^2=b^2$ because the nonzero squares are 1, 2, 4. Then $P^2=2a^6=2$ modulo 7. Since $P/H$ is a rational cube of a 7-unit, its square is 1 modulo 7, a contradiction. The primitive hypotenuse is coprime to 2, 3, and 7. It follows that the valuation of the product of the two primitive legs at each of 2, 3 and 7 is a **positive multiple of three**. In particular $42^3$ divides that product. The [Lean proof at 7](Leg7.lean) checks that exactly one primitive leg is divisible by 343.

The [reverse search](../pythagorean-targets/README.md) starts from triangles satisfying this necessary condition and tests compatible heights beyond the three-base census.

To reproduce with Python 3, SymPy and PARI/GP, run from this directory:

```sh
python3 fibres.py ../pythagorean-k3/points-30000.json fibres-30000.json
python3 audit/independent.py
python3 progression/check_rows.py
gp -fq progression/verify.gp
```


## Three summand squares cannot add up to the target square

Suppose instead that $F^2=A^2+B^2+C^2$ for three of the five positive bases. Expanding the cube in the original sextic equality gives

$$D^6+E^6=3(A^2+B^2)(B^2+C^2)(C^2+A^2).$$

Every positive integer sum of two squares has even valuation at 3. To see this, divide the two bases by their largest common power of 3. Their squares then sum to 1 or 2 modulo 3. Thus the left side, a sum of the squares of $D^3$ and $E^3$, has even valuation. All three parenthesized factors on the right have even valuation as well. The leading factor 3 makes the right-hand valuation odd. This rules out this three-base relation for every size and permutation. [Lean proof](ThreeSquares.lean)
