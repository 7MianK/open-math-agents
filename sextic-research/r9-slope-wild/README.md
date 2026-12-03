# Simultaneous local solubility for the 112 first-fibre slopes

Let `N=131944506981915861938433`, `t=a/b` in lowest terms. We test the two equations `b(x³+y³)=a z³` and `x⁶+y⁶+z⁶=Nw⁶` on the same projective point. All affirmative certificates have four nonzero coordinates. A projective point may be scaled so its coordinates are integral with at least one unit. Here `N≡1 mod 8`, `N≡3 mod 9`, and `N≡1 mod 7`.

At 2 or 7 exactly one of `x,y,z` is a unit and `w` is a unit, by reduction of the sixth-power equation modulo 8 or 7. If `z` is a unit, normalize `z=1` and write `x=p u,y=p v`. The slope condition becomes `t/p³=u³+v³`. At 2 every dyadic integer is such a sum: choose `u` equal to 1 or 2 so the remainder is odd, hence a cube. At 7 precisely residues `0,±1,±2 mod 7` occur. Each such residue can be reached with a nonzero unit cube for `v³` and `u∈{1,…,7}`, and the simple unit root lifts by Hensel. In this chart `w⁶=(1+x⁶+y⁶)/N` has a unit sixth root automatically. It is `1 mod 8` at 2, or `1 mod 7` at 7. These are exactly the unit sixth-power classes.

Otherwise normalize `x=1` using symmetry and write `y,z∈pZₚ`. The slope equation gives `z³=(1+y³)/t`. This is feasible exactly when `vₚ(t)` is negative and divisible by three, with the additional condition at 7 that the unit part of `1/t` is `±1 mod 7`. Choose `y=p` and extract the cube root. The same unit argument gives `w` from the sixth-power equation. For all accepted cases there is an explicit rational fixed coordinate and two rational radicands. At 7 the classification therefore tests both primitive charts, including slopes of negative valuation.

At 3 the valuations and sixth powers modulo 9 force `x,y,z,w` all to be units. Normalize `z=1`. The slope must be integral; `Y=t−x³` must be `±1 mod 9` and `1+x⁶+Y²≡N mod 27`. These are necessary and sufficient, since a 3-adic unit is a cube precisely when it is `±1 mod 9`, and a unit is a sixth power precisely when it is `1 mod 9`. The values only depend on `x mod 9` because its cube is then fixed modulo 27. Testing six representative unit classes suffices.

## Counts

|Places|Passing slopes|First by max(a,b)|
|---|---:|---|
|2|111|107041/117992|
|3|112|107041/117992|
|7|20|159152/90641|
|2, 3, 7|20|159152/90641|

The only dyadic exclusion is `885087/387328` with `v₂(t)=−8`. For the first slope passing all three primes, take `z=1,x=2` at 2 and 3 and `z=1,x=49` at 7. The variable cubic radicand is respectively `−565976/90641` and `−10663663857/90641`. The other coordinate comes from `w⁶=(x⁶+(t−x³)²+1)/N` in both cases.

[Exact radicals and obstruction certificates](certificates.jsonl) · [Raw projective points to 18 p-adic digits](raw-roots.jsonl) · [Independent checks](verification.txt)

`python3 local.py` constructs all certificates. `python3 verify.py` independently checks all 243 affirmative instances by direct root lifting and simultaneous substitution in both equations modulo `p^18`; all 93 negative instances have empty primitive projective charts modulo 512 or 2401. The unit-power criteria above prove that the affirmative points lift to `Qₚ` with arbitrary precision. This directory alone establishes no claim at the other places.
