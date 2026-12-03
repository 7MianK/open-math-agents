# Gaussian sixth powers and a modulo-nine obstruction

For a residue pair representing $a+b\sqrt r$, `qpow` multiplies in the two-dimensional quadratic algebra. In the Gaussian case $r=-1$, a pair is a unit modulo nine exactly when at least one coordinate is prime to three. The six-power image on these pairs consists precisely of $1,-1,i,-i$. All other pairs have sixth power zero.

The real component of $(a+bi)^5(a-bi)$ is $1$ modulo nine at every unit pair and $0$ at every other pair. Thus for any finite list of pairs the sum of the real components is its number of unit entries modulo nine. If one through eight entries are units, the sum is nonzero. The list may contain repetitions and arbitrarily many additional nonunits. `no_real_derivative_zero_of_length_le_eight` expresses the consequence for at most eight total entries with a unit among them.

For $r=3$ and $r=-3$, the real component of $(a+b\sqrt r)^6$ is $1$ exactly when $a$ is prime to three, and $0$ otherwise. At modulus three the Gaussian product $(a+bi)^5(a-bi)$ itself is $(1,0)$ for any nonzero pair. The two `axis_` declarations also give the separate parity and divisibility argument for up to five unit terms.

[GaussianSix.lean](GaussianSix.lean) imports `Mathlib.Data.ZMod.Basic`. These are finite algebra and counting statements. An application to rational curves must justify the specialization and identify the derivative terms in that setting.

Run `bash verify.sh /workspace/lean-check` against the pinned project to compile the file, print all ten axiom reports and replay the resulting module with `leanchecker -v`. The checker used Lean 4.33.1 and Mathlib commit `0df444a360eaa60ab8c11dca51a86af692955474`. [verification.txt](verification.txt) records the successful run.
