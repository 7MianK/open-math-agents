# Continued fractions and the two missing sixth powers

Let `1 ≤ a ≤ b ≤ c ≤ 100` and `gcd(a,b,c) = 1`. Set `S = a⁶+b⁶+c⁶` and `α = S^(1/6)`. Suppose that positive rational numbers `x,y` and coprime positive integers `F,g` satisfy

    F⁶ = S g⁶ + x⁶ + y⁶,       1,400,001 ≤ F ≤ 10¹².

Then **F/g − α > 1/g²** and hence **x⁶ + y⁶ > 6 S^(5/6) g⁴**. In a separate complete census with `c ≤ 40` and `10¹¹ ≤ F ≤ 10¹²`, the fraction `F/g` cannot be any upper intermediate convergent of `α`. These statements concern normalized triples. In a primitive integral solution the scale common to the three chosen bases and the right-hand base may be removed, leaving a rational missing pair.

## Coverage and results

For a regular continued fraction, an index with partial quotient `m` gives the fractions `(p[n-2]+k p[n-1])/(q[n-2]+k q[n-1])`, for `1 ≤ k ≤ m`. At each upper index the main census takes `k ≤ 64` and `k ≥ m−64`, including all upper principal convergents. The second census takes every `k` in range. The two censuses overlap.

| | Main census | Complete intermediate census |
|---|---:|---:|
| Maximum triple base | 100 | 40 |
| Inclusive range of F | 1,400,001 to 10¹² | 10¹¹ to 10¹² |
| Primitive sorted shapes | 141,826 | 9,389 |
| Upper fractions | 5,748,458 | 299,107 |
| Upper principal convergents included | 804,590 | 8,957 |
| Pass normalized conditions at 2, 3, 7 | 65,169 | 4,449 |
| Distinct positive differences sent for factorization | 2,804 | 133 |
| Excluded after a certified inert prime valuation | 1,638 | 82 |
| Remaining, everywhere locally soluble | 1,166 | 51 |
| Unordered absolute Gaussian norm representations tested | 7,868 | 378 |
| Positive integral sixth-power completions | 0 | 0 |
| Ruled out over the rationals by coprime-factor descent | 1,105 | 42 |
| Ruled out over the rationals by Gaussian descent | 56 | 9 |
| Ruled out over the rationals by joint descent | 5 | 0 |

## Why the main census proves a gap

Choose consecutive convergents `pₙ/qₙ, pₙ₋₁/qₙ₋₁` with `qₙ ≤ g < qₙ₊₁`, taking the last admissible index when a denominator repeats. Write `y₀ = qₙ₋₁/qₙ` and let `t = [aₙ₊₁; aₙ₊₂,…]`, so `α = (tpₙ + pₙ₋₁)/(tqₙ + qₙ₋₁)`. Unimodularity gives unique integers `r,s` with `(F,g) = r(pₙ,qₙ)+s(pₙ₋₁,qₙ₋₁)`. Put `Q=g/qₙ=r+s y₀`, so `1 ≤ Q < t+y₀`. The determinant identity gives

    g² |F/g − α| = Q |s − Q/(t+y₀)|.

If this is at most 1, then `s=0` or `s=1`, since `0<Q/(t+y₀)<1`. In the first case primitivity forces `r=1` and gives a principal convergent. In the second case the reciprocal of the error expression is `1/(r+y₀)+1/(t−r)`. Since `t` is irrational, at least one of the two positive denominators is strictly smaller than 2. Thus `r=0,1` or `r ≥ floor(t)−1`. These give an earlier convergent or one of the first or last intermediate fractions in its block. All upper possibilities in this numerator range occur in the main census. The actual integer checks below rule out every one of them. Finally `F⁶−(αg)⁶ > 6(αg)⁵(F−αg)` by expanding the power, proving the bound on the missing sum.

## Exact arithmetic and positive controls

The enumerator computes the integral part by an integer sixth root and obtains each partial quotient by a monotone binary search on the sign of `(pₙ₋₁+kpₙ)⁶−S(qₙ₋₁+kqₙ)⁶`. It verifies that every shape in the census has irrational sixth root. To classify the last candidate block it searches through at least the numerator cap plus the requested wing width. All sign and residual operations use GMP integers. [Enumerator](candidates.cpp)

For the residual `N=F⁶−Sg⁶`, a rational completion is integral at 2, 3 and 7. Indeed a primitive sum of two integral sixth powers has valuation at most one at 2 and zero at 3 and 7. Exactly one of the five bases must be a unit at each prime by reduction modulo 8, 9 and 7. Otherwise, if the right-hand side vanishes in that modulus, all five bases would be divisible by that prime, contradicting the normalization. When `p∤g` the triple must contain the exceptional unit, and `F⁶≡Sg⁶ (mod p⁶)`. The second filter checks the possible binary unit classes and inert valuations. Every remaining residual is factored by PARI with an individual unconditional `isprime` check on each factor. The existing local criterion explains completeness of the local tests for the binary diagonal sextic, including primes above 400. [Certified factorization](factor.py) · [Local criterion and rational descents](../r13-free-pair/README.md)

For the integer-pair check, factor each remaining residual as a Gaussian norm. A prime inert in the Gaussian integers must have even valuation for a norm and valuation divisible by six for a sum of two rational sixth powers. For a split prime with `p=ππ̄` and exponent `e`, the enumeration multiplies by each `πʲπ̄^(e−j)` for `0≤j≤e`. For 2 it uses `(1+i)^e` and for an inert prime it uses the rational factor `p^(e/2)`. Gaussian unique factorization enumerates all representations up to units, signs and coordinate order. Integer roots test whether both positive coordinates are cubes. For unrestricted rational completions, after stripping sixth powers the existing coprime-factor, Gaussian and joint Gaussian–Eisenstein descents exclude all remaining classes. [Norm enumeration](recover.py) · [Rational classifier](../r15-segre-product/free_second.py)

An independent enumerator brackets each algebraic sixth root between adjacent rationals of denominator `2¹⁹²` and computes ordinary Euclidean continued fractions at both endpoints. All 506 upper fractions match the sign-based implementation across 38 tests, including boundary truncations. Synthetic scalar controls `S=(F⁶−N)/2⁶` plant the principal convergent `F/2`. Taking `F=1,400,129, N=65` recovers the integer pair `(1,2)`. Taking `F=1297, N=164,634,913` recovers `(44/5,117/5)` after exhaustive norm enumeration at denominator 5, and exhaustively finds no integer pair. These controls test the arithmetic with chosen scalar inputs. [Independent checks](audit.py) · [Control output](audit.txt)

## Reproduction

Run from this directory with Python 3, SymPy, NumPy, PARI/GP, and a C++17 compiler with GMP. The adjacent descent sources linked above must be available. Use fresh factor-output paths to repeat all primality proofs.

```sh
g++ -std=c++17 -O2 candidates.cpp -lgmpxx -lgmp -o /tmp/upper-cf
python3 audit.py /tmp/upper-cf
/tmp/upper-cf 100 1400001 1000000000000 64 > /tmp/main-cf.txt
/tmp/upper-cf 40 100000000000 1000000000000 all > /tmp/all-cf.txt
python3 factor.py gp /tmp/main-cf.txt /tmp/main-cf-factors.jsonl
python3 factor.py gp /tmp/all-cf.txt /tmp/all-cf-factors.jsonl
python3 recover.py /tmp/main-cf.txt /tmp/main-cf-factors.jsonl --live /tmp/main-cf-live.jsonl
python3 recover.py /tmp/all-cf.txt /tmp/all-cf-factors.jsonl --live /tmp/all-cf-live.jsonl
```

[Main enumeration](candidates-100.log) · [Main recovery](recovery-100.txt) · [Complete intermediate enumeration](candidates-all-40.log) · [Complete intermediate recovery](recovery-all-40.txt)
