# Four-cube seed exclusion through reduced base height 30

Fix a primitive unordered positive triple (a,b,c), set S=a³+b³+c³ and P=(ab)³+(ac)³+(bc)³, and require F³=U³+S. Completing this seed to a five-to-one sextic equality would require E⁶=2SU³+2P. The certificate rules out all 4,027 triples with c≤30 for arbitrary positive rational F,U,E. It covers every positive rational common scaling. It conditions on the additional four-cube identity and is not a resolution of the unrestricted sextic problem.

## Exhausting the local charts

For vₚ(U)≥0 the two polynomial expressions defining F³ and E⁶ both have to be powers at the same U modulo pᵏ. An unknown zero residue passes the test. For vₚ(U)=−j<0, put z=1/U=pʲw with w a unit. Then (F/U)³=1+Sz³ and (E/U)⁶=z³(2S+2Pz³). For the finitely many small j the verifier enumerates every unit w modulo pᵏ; it retains the factor 3j in the valuation test. Once vₚ(P)+3j≥vₚ(S)+δ, where δ is 2 at p=3 and 1 otherwise, (2S+2Pz³)/(2S) belongs to 1+p^δ Zₚ, hence is a p-adic cube. At 3 the units that are cubes are exactly those congruent to ±1 modulo 9. For p≠3 cube extraction on 1+pZₚ follows by Hensel's lemma. Only primes for which 2S has certified noncube class are used. Thus the entire tail of denominator valuations is excluded. The verifier uses independent affine residues and enumerates actual units on each pole chart.

4,012 triples are excluded this way. For two more triples a single prime with vₚ(S)=1 and p∤P suffices. At integral U, 2P is not a sixth power modulo p. At a pole, vₚ(2SU³+2P)=1+3vₚ(U), which cannot be divisible by six. The primes are 103 and 41507 for (3,6,26) and (20,24,27), respectively. The verifier checks primality, valuations and the full sixth-power residue condition independently.

## Plane cubic projections

12 triples are excluded via A·l³+B·r³=C. The two projections used are (l,r)=(F,U) with (A,B,C)=(1,−1,S), and (l,r)=(E²,U) with (A,B,C)=(1,−2S,2P). For each, X=−4ABlr and Y=4AB(A·l³−B·r³) give a point on Y²=X³+(4ABC)². A positive solution has X>0. The independently checked intervals returned by PARI ellrank are [0,0] in all 12 cases. The rational torsion order is 3 and its generator has X=0. Its negative also has X=0, and the only remaining point is the identity. See curves.json for the individual certificates. [PARI rank documentation](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellrank)

## Final triple

The remaining (2,9,16) is excluded by the rational rank-one projection detailed in terminal.md. This argument checks independently the rational group rank and torsion, its mod-5 and mod-19 images, and the necessary unit residue at the pole. An independent rank-one and mod-7/mod-19 verification is included in second-curve/README.md. A third argument in elementary/README.md uses denominator valuations, unique integer factorization, and congruences modulo 9 to exclude the same triple.

## Reproduction

Run `python3 verify.py` with Python 3 and PARI/GP available as `gp`, or set the environment variable `GP` to its absolute path. The recorded run uses 2.17.2. For the supplemental elementary congruence checks run `python3 elementary/certificate.py`. This certificate uses integer arithmetic and elliptic-descent software; these computations have not been formalized in Lean.
