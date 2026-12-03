# A Pythagorean obstruction to three equal sixth powers

For positive natural numbers $a,b$ satisfying $a^2+b^2=f^2$, the product $abf$ cannot be a natural cube. As a consequence, $a^6+b^6+3c^6=f^6$ is impossible for every natural number $c$.

The Lean proof divides the triangle by the gcd of its legs. The common divisor divides the hypotenuse by the square identity and divides a proposed cube root of the product by cubing the divisor. In the resulting primitive triangle the sides are pairwise coprime. A cubic product then makes each side a cube. Their squares would give a nonzero solution of the Fermat equation with exponent three, excluded by Mathlib's proof. The sixth-power consequence follows by cubing the Pythagorean identity and cancelling.

## Reproduction

Run the following command with a checkout of the pinned Mathlib environment.

    bash verify.sh /workspace/lean-check

The script compiles the theorem, prints its axioms and invokes Lean's kernel replay tool on the compiled declarations. The transcript records Lean 4.33.1 and Mathlib commit 0df444a360eaa60ab8c11dca51a86af692955474. Both theorems use only the standard foundations listed by Lean, namely propositional extensionality, classical choice and quotient soundness.

## Files

* [Phase311.lean](Phase311.lean) contains both theorem statements and their complete proofs.
* [verify.sh](verify.sh) recompiles the source into a temporary directory and invokes leanchecker.
* [verification.txt](verification.txt) records the compiler, Mathlib revision, both axiom lists and the successful declaration replay.
