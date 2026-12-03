# Fixed-sum exclusions with certified number-field inputs

For each of the 437 archived positive residuals \(N\), there is **no rational projective solution** to
\[
 32Nz^6=c^6+135c^4h^2+1215c^2h^4+2777h^6,
\]
the entire ternary sixth-power fibre with prescribed pair sum \(s=3/2\). The result is valid at every height, allows either sign and includes the coordinate hyperplanes. This statement concerns the recorded 437 values of \(N\) and this fixed sum.

Two independent chart enumerations give local contradictions for 431 residuals. The six remaining seed indices, in the original zero-based order, are 19, 113, 192, 318, 336 and 394. For the odd-prime global restrictions, map this plane curve into the two elliptic curves described below. Each rational point on either elliptic curve has a fixed global 2-Selmer label. For five of the six residuals no pair of labels is compatible with the listed local source images. Each 2-cover computation used fully certified cubic class groups and fundamental units in PARI/GP 2.17.2.

| Seed | Certificate |
|---|---|
| 19 | 5, 13, 19 |
| 113 | 5, 13, 17, 19 |
| 192 | 13, 37 |
| 318 | 5, 13, 17, 19 |
| 336 | The reciprocal elliptic curve has rank zero and trivial rational torsion |
| 394 | 5, 13, 17, 23, 37 |

For 336 the rank call returns \([0,0,2,[]]\) on the reciprocal curve, with full cubic-field certification. At the good primes 5 and 7 direct counts give 6 and 7 points. The two group orders force trivial rational torsion. Thus the reciprocal image is the identity, requiring \(c=0\). But \(13\parallel32N\) and \(13\nmid2777\), which contradicts \(32Nz^6=2777h^6\). [Data for all six elliptic certificates and the rank-zero check](publish-data.json)

For \(s=7/8\) the same archive proves local or elliptic obstructions at every height for 436 of the 437 residuals, without imposing any field condition. For the remaining seed 3, the extra square condition with \(d=541977\) is impossible at the level of global Kummer labels at just \(p=103\), even though that genus-31 curve is everywhere locally soluble. The companion cubic norm descent independently excludes the entire remaining seed-3 genus-10 fibre without fixing \(d\). Additional separately certified unrestricted rows are seed 71 at \(5/2\), seed 283 at 6, seed 319 at \(7/6\) and \(15/4\), seed 8 at 9, seed 244 at \(12/13\), and seed 241 at 14. [Local obstructions at \(7/8\)](family-local.json) · [Local obstructions at \(3/2\)](family-local-3-2.json)

## What the verifier checks

For general \(s=a/b\), put \(q=a^6+32b^6\), \(K=32N\). Define \(f_1(u)=u^3+15a^2u^2+15a^4u+q\) and \(f_2(v)=v^3+15a^4v^2+15a^2qv+q^2\). The two elliptic curves are \(Y^2=K^3 f_i(X/K)\). The projective source points map by
\[
 (X_1,Y_1)=(Kc^2/h^2,K^2z^3/h^3),\qquad
 (X_2,Y_2)=(Kqh^2/c^2,K^2qz^3/c^3).
\]
At \(h=0\) the direct image is the identity. At \(c=0\) the reciprocal image is the identity.

At each good prime the saved rational 2-cover \(y^2=H(t)\) has a marked local pair with unit \(y\). It lifts by Hensel and its image gives the corresponding localized Kummer coset modulo doubles. The verifier checks the cover-map polynomial identities, both complete finite groups, the doubling subgroups, every projective source image and every possible pair of global labels. The planted rational source \(c=-3,\ h=z=1,\ s=7/8,\ N=2^6+5^6+8^6\) retains its two nonzero labels. [PARI 2-cover documentation](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ell2cover)

For the separate local contradictions it exhausts all ratios on the two charts \((c,1)\) and \((1,h)\), with \(p\mid h\) in the second chart. It divides all sixth-power factors of the local prime out of \(K\) before comparison with sixth powers, so negative valuations of a rescaled \(z\) cannot introduce extra projective ratios. At the listed primes with \(v_p(K)\not\equiv0\bmod6\), \(p\mid h\) would force the sextic value to be a unit and is impossible. Root absence on the affine chart is proved by the exact computation \(\gcd(f_1(x^2),x^p-x)=1\) over the finite field. Every listed prime is proven prime.

## Files and reproduction

The following eight files from this directory plus the canonical residual data suffice to reproduce the unconditional statements. Paths should preserve the directory layout.

- PUBLISH.md
- publish-data.json
- publish_check.py
- sieve.py
- verify.py
- audit_local.py
- family-local.json
- family-local-3-2.json
- ../ternary-brauer-r8/factors.jsonl

Run Python with SymPy and PARI/GP 2.17.2. Set the environment variable GP to your executable if necessary.

~~~sh
python publish_check.py
python publish_check.py --recompute
~~~

The second command regenerates the displayed 2-cover maps and runs full bnf certification on each number field. The compact data include only elliptic rows for which that certification succeeded, so none of these statements assumes GRH. The larger exploratory census in the parent research directory contains additional deductions from provisional class and unit groups. Those rows are outside the scope of this subset.
