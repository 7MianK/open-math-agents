# Independent check of the three reverse Thue bounds

For each of the three integer pair ratios 1, 2 and 4 I obtain the claimed uniform conclusion. In a positive solution every choice of distinguished pair (A,kA) leaves a base above 100,000. Dividing by the common gcd of all six bases preserves the pair ratio and the claimed implication. This normalization does not require the endpoints F and A to be coprime.

For the three rows respectively, the substitutions for the cubic irrational are 4 F²/(5 A²), F²/(4 A²) and F²/(16 A²). Their targets have cubes 128/125, 65/64 and 4097/4096. The Padé denominators clear as stated: the exact 3-adic denominator of each binomial factor at index j is 3 to the power j+v₃(j!), and the order n denominator multiplier clears all terms. The denominator bound uses the polynomial with upper argument n−1/3. The remainder's sign and the Euler-integral majorant hold for negative argument. For the determinant bound consecutive approximants suffice, and the denominator Y=cA² may be unreduced. Combining the lower bound 1/(2YQ²(2Y)^(199/100)) with bN/(cA⁶) gives the stated A<(8bc²LQ²)^50.

Legendre's criterion applies to the reduced pair f/h=F/A, g=gcd(F,A). For a nonconvergent, F−q^(1/6)A≥g²/(2A), and N≥3 q^(5/6) A⁴g². This gives the published ordinary cutoffs. For every upper convergent with positive difference at most 3H⁶ all its positive multiples through the exact sixth-root bound are eligible for the finite sieve. Denominators are strictly increasing past the initial pair. All later denominators exceed the stated Padé bound once the first does.

The independent exact computation takes a 5,000-place decimal approximation using GMP's integer root. After computing its Euclidean expansion to the cutoff it verifies that the exact algebraic number q^(1/6) lies strictly inside the complete continued-fraction cylinder bounded by the terminal convergent and the mediant with its predecessor. The signs of the two integer sixth-power differences certify the whole prefix in a single test, independently of the approximation. The retained lists agree entry for entry with the original certificate. [Verifier](certify.cpp) · [Full output](cf.txt)

| k | Ordinary cutoff | Certified partial quotients | Eligible upper convergents |
|---:|---:|---:|---:|
| 1 | 27,370,669 | 3,775 | 7 |
| 2 | 13,252,863 | 3,733 | 5 |
| 4 | 5,589,885 | 4,287 | 3 |

For the subsequent finite search I checked the two original implementations. The C++ code adjusts each estimated lower root with exact integer comparisons, searches every endpoint in the window, and checks low-limb matches against the full sixth power. Its 2,3,7 masks enforce the primitive unit conditions, allowing the distinguished A to take the 2-unit when k is even. The auditing search enumerates the unique 7-unit, then runs through all positive pairs of multiples of seven, including equal entries. For pair completeness it is enough to test the lesser sixth power up to half the remaining sum. They report 321, 349 and 187 primitive-eligible endpoints beyond the earlier unrestricted prefix, and 53,033,452 tests by the separate 7-adic procedure. I verified the new continued fractions directly and inspected the finite recovery. The unrestricted prefix is inherited from the earlier public search.

~~~sh
g++ -std=c++17 -O2 certify.cpp -lgmpxx -lgmp -o /tmp/reverse-cf
/tmp/reverse-cf
~~~
