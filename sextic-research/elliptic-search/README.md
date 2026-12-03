# An elliptic-curve search for a sextic identity

The search sought positive integers with five sixth powers equal to one sixth power. It tested four infinite sequences of candidate points, up to a finite multiplier bound. No tested point gave a witness.

## Reproduce the calculation

Run these commands from this directory with Python 3.9 or newer. The script uses the standard library and does not need a network connection.

```sh
python3 search.py > reproduced.json
diff -u result.json reproduced.json
```

The defaults are quartet entries at most 9, common denominator at most 170, positive multipliers at most 1,000,000, and sieve primes below 600. The JSON records the primes actually used for each point. The program stops sieving a given point when every multiplier has been excluded.

## Constructing candidates

Fix four summand bases equal to a common positive integer times a primitive quartet $(a_1,a_2,a_3,a_4)$, and put $K=\sum_i a_i^6$. The common factor is denoted by $k$. Writing the fifth base as $b$ and the right-hand base as $z$ gives

$$r^3+s^3=K,\qquad r=(z/k)^2,\qquad s=-(b/k)^2.$$

Conversely, a cubic point with one coordinate a nonzero rational square and the other the negative of a nonzero rational square yields a positive integral sextic identity after clearing denominators. The five bases need not be distinct.

There are 444 primitive nondecreasing quartets with entries from 1 through 9. To find rational points of the form $(r,s)=(u/w,v/w)$, the script takes $1\le w\le170$, $u\ge v$, and $\gcd(u,v,w)=1$. For $N=Kw^3=u^3+v^3>0$, the positive integer $d=u+v$ divides $N$ and satisfies

$$4N/d-d^2=3(u-v)^2.$$

Enumerating its divisors and testing squareness and parity recovers every such point, including points with a negative coordinate. This produced three seeds. A fourth seed was taken from the rank-one curve with LMFDB label 121203.c1. Its listed weighted projective generator $(3283,138493,9)$ is the affine point $(3283/81,138493/729)$ on $y^2+y=x^3-30301$. The substitution $X=4x, Y=8y+4$ and the inverse formulas below give $(r,s)=(5353/1323,1208/1323)$. The script verifies the curve equation directly. [Curve and generator](https://www.lmfdb.org/EllipticCurve/Q/121203/c/1)

## Finite-field sieve

For any seed on $r^3+s^3=K$, use its point $P$ on $Y^2=X^3-432K^2$ given by

$$X=12K/(r+s),\qquad Y=36K(r-s)/(r+s).$$

When $X\ne0$ the inverse formulas are

$$r=(36K+Y)/(6X),\qquad s=(36K-Y)/(6X).$$

For every integer $1\le n\le10^6$, the sieve tests reductions of $nP$. It skips primes dividing $6K$ to ensure good reduction and invertibility of 6. It also skips a prime if either affine coordinate of the seed has a denominator divisible by that prime.

At each remaining prime $p$, elliptic-curve addition commutes with reduction. Repeated addition of the reduced seed gives its order and the necessary square condition for each multiplier class modulo that order. If the reduction of a multiple is the point at infinity or has $X=0$, its class is kept. In these cases the inverse formulas cannot safely reject the multiple. Otherwise both inverse coordinates are integral at $p$, so a rational square must reduce to a quadratic residue, including zero. Both coordinate orientations are tested. A failure eliminates the multiplier over the rationals. Negation of an elliptic point exchanges $r$ and $s$, so the same sieve covers the negative multipliers.

## Results and scope

| Quartet | K | Seed as (u,v,w) |
|---|---:|---|
| (1,1,1,2) | 67 | (5353,1208,1323) |
| (2,2,3,4) | 4953 | (1087,−358,63) |
| (2,3,7,7) | 236091 | (550,179,9) |
| (3,4,6,8) | 313625 | (775,−710,7) |

All four sequences had zero surviving multipliers. The program also computes the first 15 positive multiples of each seed independently over the rationals and checks them by integer square roots. The result applies to these four points and this finite multiplier range. Larger multipliers, points outside the cyclic subgroups, and other quartet shapes can still yield candidates.

The [follow-up descent and rank-two search](descent-and-rank-two.md) excludes two of these quartets at every multiplier and tests mixed multiples of independent points for a third.
