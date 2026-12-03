# Removing the height bound on the second shape

For each fixed primitive endpoint `(f,e)` and primitive first shape `(u,v)`, set `S=u⁶+v⁶` and `Δ=f⁶−e⁶`. The second shape can have arbitrary rational coordinates if and only if the smooth projective curve

```
r⁶+s⁶=Nw⁶
```

has a point with all three coordinates nonzero. Here the positive sixth-power-free integer `N` represents the rational class `Δ/S` and its prime exponents are `(vₚ(Δ)−vₚ(S)) mod 6`. Absolute values can be used because the exponents are even. An equal pair is possible precisely in class 2, which is handled before the distinct-pair descents. An actual point yields the rational scale and a primitive five-to-one integer witness.

## The endpoint 109:84

For `f=109`, `e=84`, every first shape of height at most 5,000 was tested with no size restriction on the second shape. All 7,600,458 possibilities were excluded. Of these, 7,585,618 failed over a completion. The coprime rational-factor descent excluded 14,449, the Gaussian descent excluded 386, and the joint Gaussian/Eisenstein descent excluded the final five. The program imports the previously verified necessary tests, factors the original gap and the two coprime factors of `S` directly, and checks the computed factorizations and primality of every factor. The sorted curve coefficients use full integer arithmetic. [Unrestricted-second enumeration](free_second.py) · [Full output](free-109-84-5000.txt) · [Descent arguments and source](../r13-free-pair/README.md)

A second calculation reaches first-shape height 65,000 in a subfamily that must contain at least one of the two shapes of any representation. The primes with nonzero gap valuation modulo six are `5,13,193,2161,9781`. Let `R` be their product. Assign each required prime to any one of the two shape sums containing it. At least one shape sum then contains required primes whose product is at least `√R`. It contains a subset minimal for this inequality. The five possibilities are

```
{193,9781}, {2161,9781}, {5,13,9781}, {5,193,2161}, {13,193,2161}.
```

If `M` is the product in a subset, primitivity implies `v` is a unit modulo `M` and `u/v` is a sixth root of `−1` modulo `M`. The code lists all 432 Chinese-remainder directions. Here every `M>65000`, so each direction gives at most one positive numerator for each denominator up to 65,000. After primitivity and deduplication this gives 203,439 possible first shapes. The local tests excluded 203,026, the rational-factor descent excluded 397 and Gaussian descent excluded 16. The second shape has no height bound in this calculation either. The CRT generator was compared with brute force on the planted fractional-scale example. [CRT enumeration](heavy_first.py) · [Full output](heavy-109-84-65000.txt)

Consequently, if this endpoint has a representation, **both shapes have height greater than 5,000 and at least one has height greater than 65,000**. The search permits every positive rational relative scale and repeated bases. Denominator clearing can increase the endpoint height.

The larger search on 173:84 reaches height 12,000 for the first shape with unrestricted second shape. A ramified-prime certificate excludes the sole candidate passing the three original descents. [The mod-17 test](ramified.md)

## Other endpoints and a first shape held fixed

| Endpoint | First-shape height | Locally excluded | Coprime factors | Gaussian | Joint | Remaining |
|---|---:|---:|---:|---:|---:|---:|
| 149:84 | 3,500 | 3,708,845 | 15,267 | 194 | 6 | 0 |
| 157:84 | 3,500 | 3,719,822 | 4,243 | 243 | 4 | 0 |
| 173:84 | 3,500 | 3,705,822 | 17,482 | 923 | 85 | 0 |
| 181:168 | 3,500 | 3,715,716 | 8,117 | 476 | 3 | 0 |

There were 3,724,312 primitive first shapes for each row. These endpoints also satisfy the everywhere-local scalar product criterion. The remaining exclusions concern the unrestricted second binary curve once the first shape has been fixed. [149:84](free-149-84-3500.txt) · [157:84](free-157-84-3500.txt) · [173:84](free-173-84-3500.txt) · [181:168](free-181-168-3500.txt)

For a separate construction take the shape `(6,7)` and require `S=164305=5·17·1933` to divide `Δ`. The quotient itself is then a positive integer candidate for a sum of two rational sixth powers. Coprime endpoints force `f` to be a unit modulo `S`, and `e/f` is a sixth root of unity there. All 24 CRT directions were enumerated with `f≤1,000,000`, all `0<e<f`, `gcd(e,f)=1` and `gcd(f,42)=1`. Of 15,219,889 endpoints, 246 residual binary curves had points over every completion. Coprime rational-factor descent excluded 224 and Gaussian descent excluded 22, independently of the height of the second shape. [Divisibility-constrained construction](divisible_gap.py) · [Full output](divisible-6-7-1000000.txt)

The positive control uses `Δ=(7/5)⁶(2⁶+11⁶)(9⁶+13⁶)`. With `(2,11)` fixed, the distinct free pair `(9,13)` survives every necessary test. The separate equal-pair class 2 is retained explicitly. No rank computation is needed for any row eliminated by the descents listed above.

```sh
python3 free_second.py 5000 109 84
python3 heavy_first.py 65000 109 84
python3 free_second.py 3500 149 84
python3 free_second.py 3500 157 84
python3 free_second.py 3500 173 84
python3 free_second.py 3500 181 168
python3 divisible_gap.py 1000000 6 7
```

Run the Python programs with NumPy and SymPy installed and the sibling `r13-free-pair` sources available.
