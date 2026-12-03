# Independent cubic descent on the 20 locally soluble curves

Fix `N=131944506981915861938433` and a reduced positive slope `a/b` from the [complete local census](../r9-slope-audit/README.md). A point with `z≠0` gives `X=x/z`, `Y=y/z`, `W=w/z`, `V=b(X³−Y³)`, and satisfies

```
X³=(a+V)/(2b),    Y³=(a−V)/(2b),    V²+C=L W⁶,
C=a²+2b²=d h²,     L=2N b²,         d positive squarefree.
```

Here `W≠0` over the reals, and `z=0` at a rational point would force `N/2` to be a rational sixth power, contradicted by its valuation one at 103. The class of `A=V+h√(−d)` in `K*/K*³` for `K=Q(√−d)` must satisfy all the constraints below. Its norm is `L W⁶`, and its two conjugates differ by `2h√(−d)`.

## Exactly 770 possible global classes

Let `ν=vₚ(L)`, `δ=vₚ(C)` for any rational prime `p`. For a ramified prime of `K`, the unique ideal exponent is `ν mod 3` by the norm. For an inert prime it is `(ν/2) mod 3`, with `ν` even necessary. For a split prime let `r,s` be the two exponents, with `r+s≡ν mod 6`, and put `κ=vₚ(2)+δ/2`. The valuation of the difference at either embedding is κ. If `r≠s` then `min(r,s)=κ`. If `r=s` then `r≤κ`, `2r≡ν mod 6`; for `r<κ` the leading units agree, so the unit part of `L` must be a square at an odd `p`. The `p=2` test does not require this extra condition. These are still necessary conditions when denominators occur. At every prime outside `S={p:p|2LC}`, all exponents are multiples of three: for unequal split exponents one is zero and the sum divisible by six; equal split exponents are multiples of three. This proves that a finite valuation-mask enumeration captures all possible rational points.

Given a permitted signature `(r_P mod 3)`, choose canonical representatives 0, 1 or 2 and put `I=∏P^r_P`. A principal fractional ideal with this mask has the form `I J³`. Thus a class can occur only if `[I]∈3Cl(K)`. If so, exactly `|Cl(K)[3]|` element classes in `K*/K*³` have this mask, since the possible classes `[J]` form a torsor under the 3-torsion; replacing `J` by a principal multiple changes a generator by a cube. The unit factor contributes no ambiguity because all 20 fields have unit group `{±1}`, and both units are cubes. This count characterizes the finite universe independently of the procedure that generated its members.

`reps.py` invokes PARI’s `bnfcertify` independently on every field, including the zero-class case. It recomputes all allowable signature counts using the prime ideal class coordinates of *both* split primes. It factors each saved candidate's **entire principal fractional ideal**, verifies the outside-`S` restrictions, and verifies the exact number of candidates per signature. Where several have the same signature, their unit cubic characters at explicitly listed auxiliary split primes are distinct, proving that no class was accidentally repeated. This establishes completeness without trusting the principal-generator extraction code. There are 630 compatible signatures and 770 distinct classes. One slope has none. [Results for all fields and separating primes](reps.jsonl)

## Local checks, including poles and nonunits

`split.py` is independent of the production sieve. It uses only split primes `p≡1 mod3`, `p∤6bC`, and evaluates *both* embeddings `√(−d)→±r` at once. Write `χ(u)=u^((p−1)/3) mod p` for a unit. The signature on each embedding is `(vₚ(A) mod 3, χ(unit(A)))`. For each saved class the script lifts `r` to `1+vₚ(g²+d j²)` digits to compute the leading parts of `(g±jr)/t` exactly. Both numerator valuations are bounded by the norm valuation, ensuring the precision suffices. Classes with nonunit numerator or denominator require no omission.

If `V` is integral, then `X³,Y³` are integral. The script directly enumerates the finite cubes with `X³+Y³=a/b mod p`. At a good prime, for unit conjugates it checks `W⁶=(1+X⁶+Y⁶)/N mod p`. If exactly one conjugate vanishes modulo p, the other has known unit character `χ(u)`; the vanishing component has valuation `ν mod 3` and leading character `χ(L/p^ν)/χ(u)` by the norm identity. Thus the code can cover arbitrarily high vanishing orders, even when `W` is nonunit. Both cannot vanish because `p∤C`. At a prime of norm valuation one only the case with exactly one vanishing conjugate is allowed. If `V` has a pole, the relation `V=2bX³−a` shows the leading character at both embeddings is `χ(2b)` with valuation zero modulo three. A pole at a good prime furthermore forces `N/2` to be a local sixth power by comparing the sextic norms of the leading units. At the ramified norm prime 103 a pole is impossible since `2vₚ(V)=1+6vₚ(W)` would be odd.

Among the 19 slopes with global classes, 17 are completely eliminated by good split primes at most 331. For the last two slopes the norm-prime calculation at 103 is as follows. Each listed ordered pair of signatures can also occur in the opposite order depending on which conjugate vanishes.

|Slope|Residue root r|Necessary two signatures|Observed two signatures of final classes|
|---|---:|---|---|
|208557/727160|3|(0,46) and (1,56)|(0,1) and (1,1), classes 52 and 91|
|828688/977357|9|(0,46) and (1,1)|(0,56) and (1,56), classes 10 and 13|

The sets are disjoint in both cases. [All eliminations](split.jsonl)

`controls.py` evaluates the true element from positive integral quadruples on three other residuals. It recovers a pole at 13 for `(x,y,z,w)=(1,4393,13,1)`, an integral nonsingular point with one vanishing conjugate and `v₁₉(W)>0` for `(1,2,37298961,19)`, and a norm-prime point of valuation one at 103 for `(1,4,7,1)`. All three land in their predicted local signature sets. [Control outputs](controls.jsonl)

**Consequence.** All 20 curves have points over every completion of Q and no rational point even with unrestricted denominators. Together with the independently checked finite census, no positive slope of height at most one million completes this fixed seed. Neither the larger slopes nor the other seeds are treated by this assertion.

To reproduce, run `python3 reps.py`, `python3 split.py` and `python3 controls.py` in this directory. The first command uses the installed PARI/GP executable recorded in `reps.py`; the other computations use exact Python and SymPy arithmetic.
