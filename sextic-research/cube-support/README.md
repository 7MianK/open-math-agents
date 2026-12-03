# A prime-factor condition for all five-summand solutions

For any positive rational numbers F > E and any positive integer K = F⁶ − E⁶, at least two different primes outside S = {2, 73, 4861} have valuations in K that are nonzero modulo 3. Therefore every four-term sum obtained by omitting one of the five bases in a proposed solution must pass this test. Changing the common scale by a rational factor multiplies K by a sixth power and preserves these valuations modulo 3.

Write F = t f and E = t e with f and e relatively prime positive integers. Put M = f³ − e³ and P = f³ + e³. Since gcd(M,P) divides 2, the odd primes dividing these two integers are disjoint. It suffices to prove that each integer has a prime outside S with valuation nonzero modulo 3.

If such a prime were absent, the relevant integer would be c times a rational cube, with c = 2ⁱ 73ʲ 4861ᵏ and i,j,k in {0,1,2}. Dividing its two constituent cubes by the common cube produces r³+s³=c with both r and s nonzero and of unequal absolute value. The curve maps to Y²=X³−432c² by X=12c/(r+s), Y=36c(r−s)/(r+s). Conversely r=(36c+Y)/(6X) and s=(36c−Y)/(6X). The signs allow the same test for both M and P.

The [27 exact rank and torsion calculations](certify.txt) give rank bounds [0,0] in every case, and certify the class and unit data for all 15 distinct number fields used in descent. For c=1 the only affine pairs (r,s) are (0,1) and (1,0); for c=2 the only pair is (1,1). The other 25 curves have no affine rational point. Thus each factor contributes a distinct prime outside S.

For example, the four bases (34,39,53,54) give K = 52,022,820,602 = 2 · 4861 · 5,351,041. The last factor is prime, leaving only one prime outside S. These four bases cannot be extended to a solution at any common scale. Another example is (6,10,16,51) with K = 17,614,111,673 = 73 · 241,289,201. The affine curves F⁶−E⁶=K pass the local tests at every prime: choosing E with sufficiently negative valuation makes 1+K/E⁶ a sixth power arbitrarily close to 1. [Exact examples](examples.txt) · [Detailed proof in Chinese](proof-zh.md)

Applying the condition simultaneously to the five omitted sums requires at least three distinct primes outside S across the five sums. The incidence argument also restricts the residues at any odd prime dividing four of them. [Proof and Lean-verified finite-field identities](incidence.md)

Run PARI/GP from this directory to reproduce the certificate and the examples.

```sh
gp -q -f -s 256M certify.gp
gp -q -f examples.gp
```


The [additional twists](family.txt) certify 25 two-prime sets and six three-prime sets. Each set gives a separate necessary condition. See the [exact input](family.gp) for all combinations.
