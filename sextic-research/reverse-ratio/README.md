# A 31-adic obstruction for four sixth powers

Write the right-hand base as $Fh$ and one of the five left-hand bases as $Eh$, with $1 \leq E < F$, `gcd(F,E)=1`, and $h>0$. The remaining four positive bases would have to satisfy

$$
a^6+b^6+c^6+d^6=(F^6-E^6)h^6.
$$

**For every such identity, the exponent of 31 in $F^6-E^6$ is divisible by six.** The nonzero sixth-power residues modulo 31 are 1, 2, 4, 8 and 16. A sum of at most four of these has at most four binary ones. The positive multiples of 31 in range, 31 and 62, each have five. Therefore 31 divides a positive sum of four sixth powers only when it divides all four bases. Dividing each base by 31 repeatedly gives the valuation condition. The Lean theorem `five_ratio_obstruction` proves it for every positive scale.

Among all coprime pairs $1\leq E<F\leq5{,}000{,}000$, **1,424,829,509,702 ratios** violate this condition. The census uses Möbius inversion to count pairs whose sixth powers agree modulo 31. It then enumerates the six unit ratio classes modulo $31^6$ and computes the exact valuation for the 33,184 pairs reaching valuation six. Of those, 32,114 have a positive valuation divisible by six.

## Finite search

Both passes require `14 | E`, `3 ∤ E`, `gcd(F,42)=1`, `gcd(h,42·31)=1` and $F^6\equiv E^6\pmod{3^6}$. For every selected ratio and scale, the search covers **all four remaining positive bases, including repetitions**.

| Pass | Exact domain | Completed cases |
| --- | --- | ---: |
| Small ratios | $F\leq256$, $4096\leq h\leq8191$. The valuation test excludes $F:E=187:56$ at every scale. | 5,670 across five ratios |
| Lifted ratios | $F\leq5{,}000{,}000$, $31^6\mid F^6-E^6$, $1\leq h\leq128$, and `floor(sixth_root((F⁶−E⁶)h⁶ / 31⁶)) ≤ 2,000,000`. All seven qualifying ratios have valuation six. | 41 across seven ratios |

No identity occurred in the 5,711 cases. Their largest right-hand base was **108,948,017**. The four free bases are divisible by 3. Modulo 8 and 7, respectively, exactly one of them is odd and exactly one is a unit modulo 7. The search enumerates both placements of those exceptions using the Chinese remainder theorem. The residual sum has two or three bases divisible by 42. For three, the search enumerates a possible smallest base. A two-pointer scan checks every remaining pair.

## Reproduction

The numerical checks require Python 3 and a C++17 compiler supporting unsigned 128-bit integers. From this directory run

```sh
python3 verify.py
```

This builds the programs in a temporary directory, runs their positive controls, regenerates all cases, repeats the census and both searches, and compares the counts with `results.json`. A separate Python integer pair table cross-checks the lifted ratio 2,944,541:2,930,956 at scale one.

To include the Lean proof and its axiom audit, run

```sh
python3 verify.py --lean-project /path/to/mathlib-project
```

The proof was checked with Lean 4.33.1 and mathlib commit `0df444a360eaa60ab8c11dca51a86af692955474`. Its axiom dependencies are `propext`, `Classical.choice`, and `Quot.sound`.
