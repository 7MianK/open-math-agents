# Excluding four-base ratios at all scales

In any positive five-to-one sextic solution, omit an arbitrary summand and divide the four remaining bases by their common greatest divisor. At least one of these four normalized bases must exceed 50. The upper bound of 50 in this result is on the entries of the primitive quartet. Its common scale, the fifth base, and the right-hand base are unrestricted.

## Derivation

For a sorted quartet with relatively prime entries, let K be its sum of sixth powers. A solution with this shape implies that for coprime integers F > E > 0, the difference F⁶ − E⁶ equals K times a rational sixth power. Take F and E by dividing the original right-hand and omitted bases by their gcd.

In order, the factors of the difference are F−E, F+E, F²+FE+E², F²−FE+E². Write each as a sixth-power-free positive integer times a sixth power. At every prime the sum of the four valuations is congruent to its valuation in K modulo six. Outside 2 and 3, a prime can divide at most one factor. A prime dividing either quadratic has residue 1 modulo 3 because F/E has order three or six in the residue field. At 2, the quadratics are odd; if both bases are odd, one linear factor has valuation exactly one, and otherwise all four valuations are zero. At 3, either no factor vanishes, or one linear factor vanishes together with the matching quadratic, whose valuation is exactly one. These alternatives include 2 and 3 even when absent from K.

The candidate coefficient assignments are screened modulo small prime powers. An assignment can only survive if there is a pair of residues, at least one a unit at the prime, for which all four factors belong to the assigned classes times sixth powers. The independent implementation also drops any assignment for which three times the product of the two quadratic coefficients is a square. Indeed the product of these two factors is F⁴+F²E²+E⁴. Such an assignment would make that quartic three times a square, impossible by the rational-point argument in the [quartic certificate](../elliptic-search/quartic-certificate.md).

The first implementation enumerated 38,565 global assignments across the 444 primitive sorted shapes with entries at most nine. After the local checks, the 894 remaining assignments all had quadratic coefficient product 3. A second implementation reproduced every assignment, then exhausted all 267,923 primitive sorted shapes through 50 with zero survivors. It recovered admissible assignments from 138 planted difference coefficients, independent of the four-summand condition.

The quartic certificate also gives a general necessary condition free of the cutoff: after omitting any base, the four-term sum must have a prime divisor congruent to 1 modulo 3 occurring with odd multiplicity. In `OddPrimeTransfer.lean`, the two quartic exclusions appear as explicit hypotheses of the transfer theorem. Their proofs use a written elliptic descent. The computed census is independently reproducible and has not been formalized in Lean.

## Reproduction

For the primary scan and independent checks, use Python 3, SymPy, and a C++17 compiler. Run from this directory:

```sh
python3 descent.py --out rerun9.jsonl
python3 verify_small.py --compare rerun9.jsonl
python3 export_tables.py /tmp/sextic-residue-tables.txt
g++ -std=c++17 -O3 scan_shapes.cpp -o /tmp/sextic-shapes
/tmp/sextic-shapes /tmp/sextic-residue-tables.txt 1 50 > /tmp/sextic-through50.log
diff through50.log /tmp/sextic-through50.log
python3 verify_scan.py /tmp/sextic-shapes /tmp/sextic-residue-tables.txt
```

The search records no witness or general nonexistence proof.
