# A ternary local obstruction to singular reflection pairs

Let P(T)=e⁶+2G(a,b,T)+2G(c,d,T), where

    G(a,b,T)=a⁶+15T a⁴b²+15T²a²b⁴+T³b⁶,
    H(a,b,T)=5a⁴b²+10T a²b⁴+T²b⁶.

Then P'(T)=6(H(a,b,T)+H(c,d,T)). Over Q₃ there is no nonzero coefficient quintuple with P(r)=P'(r)=0 for any r in Q₃*. Over Q₇ such primitive quintuples exist exactly when r is a nonsquare unit modulo squares. A smooth 7-adic solution with a genuine double root is given below.

Writing r=s²r₀ replaces b,d by sb,sd in G, and multiplies each corresponding H by a common nonzero factor. Each of the two equations is homogeneous of degree six in all five coefficients, allowing a primitive integral normalization after the square-class change.

## Obstruction at 3

Take r=1,−1,3 or −3. For r=1, the first equation is

    (a+b)⁶+(a−b)⁶+(c+d)⁶+(c−d)⁶+e⁶=0.

If some term is nonzero, divide the five bases by their smallest power of 3. Every unit contributes one modulo 9, and the count lies between one and five. This contradicts the equation. If all five vanish, all the coefficients vanish.

For r=±3, reduce the first equation modulo 9. It gives 2i+ε≡0, where i is the number of units among a,c, and ε is one or zero according as e is a unit or not. The only possibility is i=ε=0. Each of a,c,e is therefore divisible by 3. Divide the first equation by 27 and reduce it modulo 3. It gives 2(r/3)³(b⁶+d⁶)≡0, which forces 3 to divide b and d. This contradicts primitivity.

For r=−1, modulo 9 we have G(a,b,−1)≡a⁶−b⁶ because the mixed terms equal 15a²b²(b²−a²), a multiple of nine for every integral pair. Let i count the units in a,c and j the units in b,d. The first equation gives 2(i−j)+ε≡0 mod 9; its range from −4 to 5 forces ε=0 and i=j. Modulo 3, H has residue zero when b is a nonunit, one when only b is a unit, and two when a and b are both units. If i=j=2, the two residues sum to 1 modulo 3. If i=j=1, they sum to 2 when both units are in the same pair and 1 when the units occupy opposite pairs. The derivative cannot vanish in any such case. Finally i=j=0 makes all coefficients nonunits.

For a positive rational reflection pencil the constant and leading coefficients are positive. A repeated root of a cubic polynomial over Q is rational because its Galois orbit has total multiplicity at most three. Thus a singular binary sextic P(X²/Y²)Y⁶ of this type would have a finite nonzero double root for P over Q, contradicting the Q₃ result.

## The smooth 7-adic control

At 7 the square case is excluded by the five-term unit count modulo 7. If r=7s with s a unit, reducing the first equation modulo 7 gives 7|a,c,e, then dividing by 7³ and reducing again gives 7|b,d. Every remaining nonsquare-unit class is equivalent to r=−1.

For this last class the possible profiles (G,H) modulo seven are as follows. For two units put t=(b/a)².

| Pair | (G,H) mod 7 |
|---|---|
| Both zero mod 7 | (0,0) |
| a alone a unit | (1,0) |
| b alone a unit | (6,1) |
| t=1 | (0,3) |
| t=2 | (2,6) |
| t=4 | (5,1) |

Adding two profiles, the only primitive possibility satisfying both equations has e≡0, with t=2 in one pair and t=4 in the other. Fix c=1,d=3,e=7 and start with (a,b)=(1,2) modulo 7. The Jacobian of (P(−1),P'(−1)/6) with respect to a,b is the matrix with rows (2,1) and (5,4) modulo 7. Its determinant is 3, so multivariate Hensel gives a unique lift. The next digits give (a,b)=(36,23) modulo 49 and P''(−1)=21 modulo 49. The repeated root therefore has multiplicity exactly two. Both reflected pairs have distinct slopes modulo 7 and all five coefficients are nonzero. [Check and first five lift steps](verify.py) · [Saved output](verified.json)

[General theorem and five-term real control](GENERAL.md). The three-adic argument also gives squarefreeness for up to eight arbitrary rational binary linear forms spanning a plane.
