# A cubic-gap scale independent of both pairs

Let C=c⁶+d⁶, D=a⁶+b⁶ and T=f³−σe³ be the coefficients of the [19,692 signed seed choices](../README.md). Here the additional scale L can vary independently of U and V. The equations are

    C U⁶ + D V⁶ + W⁶ = Z⁶,        Z³−W³ = T L³.

For **18,368 of the 19,692 choices**, these equations admit no simultaneous nonzero rational solution. This permits every rational point of the cubic-gap elliptic curve and places no bound on any denominator. The remaining **1,324** choices have simultaneous solutions with all coordinates nonzero over the reals and over every p-adic field. This gives the exact local-solubility classification of all 19,692 choices. Among the 1,324 choices, 208 fail the Hasse principle on the open locus with all five coordinates nonzero. [Mordell–Weil and 2-Selmer proof](global.md) Independently, for every one of the 19,692 choices, the points ±2P, ±3P and ±4P of its signed-seed cubic, where P is the seed, yield no completion at any rational pair scales U,V.

## Small primes, including the limiting cube branches

At p=2,3,7 divide all the terms by Z, so Z=1. Remove the shared p-power of each pair of bases from C,D and absorb it into U,V. Denote the resulting coefficients and scale variables by c,d,u,v, and put w=W/Z. Then u,v,w are all integral in ℚₚ. Otherwise clear the largest coordinate pole using a p-power, obtaining a right-hand side divisible by p⁶ and exactly one to five units among the five ungrouped bases on the left. Modulo 8, 9, or 7 the sum of sixth powers is then one of 1,2,3,4,5, a contradiction. This also shows that when at least one of u,v is a unit, A=cu⁶+dv⁶ has valuation at most 2 at p=2, at most 1 at p=3, and zero at p=7.

Write m=min(vₚ(u),vₚ(v)). For m=0 enumerate w and both pair scales modulo pᵏ, with one pair scale a unit. Check that their sum is 1−w⁶ and that (1−w³)/T can be a local cube; the cube may have negative valuation at a prime dividing T. If m≥1, write 1−w⁶=p⁶ᵐ A with the same normalized numerator A from a primitive pair. Factor the left side as (1−w³)(1+w³). At an odd p exactly one factor is a unit. At 2 the smaller of their valuations is 1, and the other is at least 5. In the branch close to w³=−1, the local cube class of 1−w³ is that of 2. In the branch close to w³=1, the local cube class of 1+w³ is that of 2. These statements follow from the factor valuations: the ratio to 2 is in 1+p^(2vₚ(3)+1)ℤₚ, whose units are cubes by Hensel. Therefore either 2/T is a local cube or A/(2T) is a local cube for a normalized A. Both branches and every m are covered. This excludes 11,486 choices, with certificates at 2, 3, or 7 for 846, 4,106, and 6,534 choices respectively. [Generator](whole.py) · [Certificates](whole-excluded.json)

## Odd primes in the gap

Suppose p≡3 mod 4 divides T to an exponent not divisible by 3, with p∤D. The source identity gives C≡D mod p, so −D/C is a nonsquare. In particular, any nonzero binary sum CU⁶+DV⁶ has valuation 6 min(vₚ(U),vₚ(V)). Normalize min(vₚ(Z),vₚ(W))=0. Since vₚ(Z³−W³)≡vₚ(T) modulo three, the nonnegative valuation must be positive. Thus Z and W are both units and Z³+W³ is a unit. It follows that vₚ(Z⁶−W⁶)=vₚ(Z³−W³) is not divisible by three, contradicting the binary valuation formula. This eliminates another 6,882 choices after the small-prime tests. [Generator](tame.py) · [Prime witnesses](whole-gap.json) · [Remaining choices](whole-remaining.json)

## Every place on the 1,324 surviving surfaces

At a small prime, when 2/T is a local cube, take u,v nonzero and sufficiently p-adically small and solve w⁶=1−cu⁶−dv⁶ near w=−1 by Hensel. Then 1−w³ belongs to the cube class of 2. For the other branch choose integers i,j with A=ci⁶+dj⁶ nonzero and A/(2T) a local cube, and use u=pʳi,v=pʳj with r large. Now solve near w=1 instead. The identity 1−w³=p⁶ʳA/(1+w³) shows that (1−w³)/T is a nonzero cube. The code verifies at full local unit precision that every one of the 1,324 choices has one of these two constructions at each of 2, 3 and 7.

At every p≡1 mod 4, −1 is a sixth power in ℚₚ. Take the signed catalogue point z=f,w=σe,L=1, and U⁶=1,V⁶=−1. For any odd p≡3 mod 4, normalize the two pair coefficients by p-adic sixth powers; both resulting coefficients c,d are units, because −1 is a nonsquare. Also remove the largest cube p-power from T, replacing it with an equivalent local gap coefficient.

If −d/c is a sixth power, the binary form cu⁶+dv⁶ represents every nonzero p-adic value at p>3. To represent M, choose v=p^(−r) and solve (u/v)⁶=−d/c+M/(c v⁶) for sufficiently large r. Use the original signed rational cubic seed to supply the nonzero difference M. The calculation finds this case at every surviving ramified gap prime with nonzero valuation modulo three. When T is a unit, the constructions near w=1 and −1 apply again. In particular, at p≡2 mod 3 with unit T, every unit is a cube. At the 7-modulo-12 primes through 443 and the relevant exceptional factors of T the verifier supplies a cube-class or binary-cancellation certificate; every case succeeds.

For p>443 at the remaining good primes, the smooth genus-ten plane sextic cX⁶+dY⁶=2T Z⁶ has at least p+1−20√p>18 projective points by Hasse–Weil. At most 18 have a zero coordinate. Thus A/(2T) is already a nonzero sixth power modulo p for some normalized X,Y and is a cube in ℚₚ. The construction near w=1 applies. A real all-positive solution for Z>W follows by choosing U,V to realize the positive difference Z⁶−W⁶ and taking the signed real cube root for L. [Local verification](everywhere.py) · [Output](everywhere.txt)

## Actual elliptic multiples and controls

The elliptic seed has P=(12T/(f−σe),36T(f+σe)/(f−σe)) on Y²=X³−432T². For each positive multiple n=2,3,4, compute z,w exactly using the inverse map and select the sign of n such that z⁶−w⁶ is positive; negating the elliptic point sends (z,w) to (−w,−z). After clearing their common denominator, let M be the resulting positive difference of integer sixth powers. Scaling the two remaining pairs is possible exactly when the diagonal sextic C u⁶+D v⁶=M l⁶ has nonzero rational coordinates. All 59,076 such sextics have a local obstruction at a prime at most 397. The pre-existing diagonal local checker enumerates minimum valuation charts at each prime including 2 and 3. An exploratory good-prime cyclic sieve to p≤250 did not eliminate any complete generated subgroup on its own. [Exact search](search.py) · [Counts](summary-2-3-4.json) · [Diagonal local checker](../../r9-linked-sums/linked.py)

The independent audit recomputes the valuation and residue conditions in both small-prime branches and verifies primality and the valuations for every odd-prime witness. Two synthetic positive examples realize the two small-prime branches with a cube-gap scale genuinely different from the first pair scale. They have c,d≡1 mod 504 to model single-unit pairs at each small prime. Two further positive examples use exact doubles and triples of a real cubic seed, with constructed rational coefficients and independent scales 1/17,2/13. These examples test the local and group operations; their coefficients are not all catalogue pairs. [Verification](audit.py) · [Output](audit.txt)

Run from the parent directory with Python 3 and SymPy:

~~~sh
python3 moving/whole.py
python3 moving/tame.py
python3 moving/audit.py
python3 moving/everywhere.py
python3 moving/search.py 2 3 4
~~~
