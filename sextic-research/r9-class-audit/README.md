# Independent analytic class-number bound

Set `q=8·37·1409·1663681·14134868843801=9807640628044086463831784`, `K=Q(√q)`, and let χ be its even primitive quadratic character. The result of the [main analytic calculation](../r9-linked-class/README.md) is correct: `L(1,χ)<3.694966`. This audit does not use a class-group or regulator conjecture.

`head.cpp` independently computes the 200-million-term filtered head without using GMP, prime sieving, or multiplicative propagation. For odd `n` coprime to `3·11·23·37·41`, compute `(q/n)` directly by binary Jacobi reciprocity; for all other integers in the range the summand is zero. The two exact counts `27,499,094` positive and `27,490,337` negative, and the signed integer sum `2,290,100,673,452,203,036` with each reciprocal rounded down at scale `2⁶⁰`, agree with the main computation byte for byte. At `q<2⁸⁴` the discriminant fits unsigned 128-bit arithmetic; the summed signed terms have magnitude at most `B·2⁶⁰<2⁸⁸` for `B=200,000,000`.

The finite Fourier formula at `r=e^(−1/X)` and at 1 yields a difference of weighted logarithms. After subtracting `(log r)/2`, each summand before multiplication by χ is `½ log(1+(1−r)²/(r|1−ζ^a|²))≥0`. Using the product of all `q−1` distances bounds the absolute deviation from `L(1,χ)` by `(q−1)/(2X√q)<√q/(2X)`. At each of the four deleted inert primes one has `χ(p)=−1`; the 16 squarefree products allow inclusion–exclusion with positive coefficients `1/d`, so the total filtering error before division by `∏(1+1/p)` is `8√q/X`.

For the tail, the support is contained in integers coprime to the six primes `2,3,11,23,37,41`. Their counting function differs from the density times the upper limit by at most `2⁶`. Partial summation with the decreasing weight `exp(−t/X)/t` costs at most `128/B` at and beyond `B`. The elementary bounds `e^(−u)≤1−u+u²/2` for `0≤u≤1` and `∫₁^∞e^(−u)/u du≤1/e<3/8` give the stated integral bound. On the positive side, replacing the smoothed head by its sharp partial sum costs at most the number of *negative* terms divided by `X`. With this minor refinement, rational arithmetic yields `L(1,χ)<3.694964717`, and `R≥120537265433` suffices for ordinary class number `<48`. [Exact calculation](check.py) · [Numbers](result.txt)

## Why sixteen divides the ordinary class number

Let `E=Q(√8,√37,√1409,√1663681,√14134868843801)`. Each indicated discriminant is a positive prime discriminant: `8` corresponds to the field `Q(√2)`, and the other four are distinct primes congruent to one modulo four. Their rational square classes are independent by their distinct supporting primes, so `E/Q` is multiquadratic of degree 32 and contains `K`, the quadratic field of discriminant `q`. No rational prime outside this list ramifies in `E`. At a listed prime, exactly one quadratic generator is ramified and the other four are unramified over the local ground field. Their compositum is unramified, so the inertia group of `E/Q` has order two. Its restriction to `K/Q` is nontrivial because `q` is the fundamental discriminant and that prime divides `q`. Hence `E/K` has trivial inertia at all finite primes. Every real place splits because every generator is real. The Hilbert class field theorem therefore makes `Gal(E/K)≅(Z/2)^4` a quotient of the ordinary ideal class group. In particular `16|h(K)`. Once `h(K)<48`, the only possible orders are 16 and 32, and `3∤h(K)` follows. This argument does not require existence of a negative-norm unit.

```
g++ -O3 -std=c++17 -Wall -Wextra head.cpp -o /tmp/r9-direct-character
/tmp/r9-direct-character > direct-head.txt
cmp direct-head.txt ../r9-linked-class/head.txt
python3 check.py
```
