# A signed equal-sum-of-cubes construction

Restrict a positive sextic counterexample to the family (F^3+C^3=A^3+B^3). Choose rational (0<h<1) and (w=3-h). The four entries before a common positive rescaling are

```
A₀ = 3w²+1−h⁶−6h³w          F₀ = A₀+12h³w
C₀ = h(3w²−1+h⁶−6w)         B₀ = C₀+12hw
```

They satisfy the displayed cubic identity by expansion. Their sixth-power gap is (2h^3(1-h)^3P(h)) with (P) an explicitly computed polynomial of degree 36. Put (m=u^2+2v^2), (h=u^2/m) and (P_h=m^{36}P(h)). Multiplying the four entries by (m^7/(uv)) gives gap (K=16P_h). When (K=Rk^6), divide the entries by (k). A positive rational solution of (d^6+e^6=R) then gives the original five-to-one equation by clearing denominators.

Three positive quartets from this family have fully certified factorizations of their normalized gap. Their precise integers, including (R) and (K), are in `gaussian.json`. For each row, (q) is a distinct prime congruent to 1 modulo 4.

| `(u,v)` | Normalized (R) | Digits of (q) | Gaussian allocations | Local congruences excluding all allocations |
|---|---|---:|---:|---|
| (557,378) | (2q) | 208 | 2 | 729 |
| (419,462) | (2 × 17 × 53q) | 199 | 8 | 729, 157, 277 |
| (865,168) | (2 × 12409q) | 202 | 4 | 729 |

The three Fermat sextics (D^6+E^6=R M^6) all have points over every completion of the rationals. For (p=2,3), (R ≡ 2 (mod 72)), so (R-1) is a local sixth power (unit (1 mod 8) at 2 and (1 mod 9) at 3). For odd (p ≡ 1 mod 4), (-1) has a sixth root in the residue field and in the local field, giving a point at infinity. That local-field smooth point can also be perturbed to a point with (M ≠ 0). Every other prime (p ≥ 5) is of good reduction since all odd factors of (R) split in the Gaussian integers. For (p ≤ 400), direct residue sums yield a smooth affine point. For (p>400), the smooth degree-six plane curve has genus 10, and the Hasse–Weil lower bound (p+1-20√p) is positive. The real locus has positive affine points.

A Gaussian integer obstruction rules out every rational point. Any affine rational point would give a primitive solution (d^6+e^6=Rm^6) in integers. Since (R) is sixth-power-free, (gcd(d,e)=1). In (ℤ[i]), the norm of (d^3+i e^3) is (Rm^6). No rational prime divides both coordinates, so for each split prime the whole exponent occurs in one of the two Gaussian prime factors. No inert prime divides the norm. Since (R) has 2-adic valuation 1, (m) is odd (the norm of a primitive Gaussian integer has 2-adic valuation at most 1). Unique factorization gives

```
d³+i e³ = εα(X+iY)⁶,   X,Y ∈ ℤ,   gcd(X,Y) = 1.
```

where (Norm(α)=R) and each odd prime factor has a choice between its two conjugates. The unit (ε) only changes signs or exchanges the two coordinates. Integer cubes are preserved. Thus the real and imaginary parts of (α(X+iY)^6) must both be cubes. For each prime power (m_0) in the table, the primitive projective charts `(t,1)` for every (t mod  m_0) and `(1,t)` for (p |  t) suffice: common rescaling multiplies both forms by the sixth power of a unit. Explicit enumeration in `gaussian_obstruction.py` yields the exclusions. The original curves have no rational point at infinity since (-1) has no rational sixth root. The planted case (R=730=1^6+3^6) retains both actual conjugate/unit allocations.

There is a second, independent global obstruction. Set (v=d/e, W=m/e); then (v^6+1=RW^6). The two points with x-coordinates (Rv^2) and (R/v^2) are on the same curve (y^2=x^3+R^3), with y-coordinates (R^2 W^3) and (R^2W^3/v^3). PARI gives unconditional rank bounds ([1,1]) and torsion of order two for all three curves. Enumerating all pairs of global 2-Selmer labels and intersecting their local images on this common sextic removes every label. Decisive good primes respectively are (5,7,13,67), (5,7), and (5,7,13,19,67). `symmetry.txt` reports the running intersection sizes.

## Reproducing the calculation

- `python verify_shapes.py` checks the exact sextic gap, positivity and rational coordinates, and the positive Gaussian control. It imports `squarepencil.py`, `pencil.py`, `scan.py`, `gaussian.py`, and `gaussian_obstruction.py`.
- `python targets.py` validates local points, calls PARI `isprime` for the complete factorizations, and computes torsion and ranks. The executable is named at the top of the script. Raw results are in `targets.txt`.
- `python gaussian_obstruction.py` regenerates `gaussian-obstruction.txt` with Python and SymPy. Its final optional check at split primes dividing (R) is redundant for the displayed proof.
- `python symmetry.py` replays the separate Mordell-curve sieve using cached global cover bases; it uses `../r10-ratio-covers/coupled.py` and its imports. `self-coupling-*.json` archives these bases and local intersections.
