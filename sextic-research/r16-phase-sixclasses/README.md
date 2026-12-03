# Sixth-power labels for three pair sums

Start with the [endpoint census and square-class descent](../r16-phase311/README.md). The remaining two ratios for the repeated pair have reduced (F,c) equal to (67961,8400) and (97795,48216). Write the three other bases as a/t,b/t,e/t with primitive integer quadruple. Put n=F²+c², m=F⁶−2c⁶ and K=c²(F⁴+F²c²+c⁴). The three positive integer pair sums L₁=a²+b², L₂=b²+e², L₃=e²+a² have product Kt⁶.

For p not dividing t, distribute its exponent in K among the three L's. If p divides t, the two equations say the three squares have both zero sum and zero sum of cubes modulo p. Such a denominator is a unit at 2,3,7 by reduction of the three sixth powers modulo 8,9,7. At any remaining denominator prime, the identity x³+y³+z³=3xyz when x+y+z=0 shows that exactly one of the three coordinates is zero. The other two have opposite squares, so p is 1 modulo 4. Exactly one pair sum has positive valuation and accounts for all of vₚ(K)+6vₚ(t). Consequently the three classes modulo sixth powers have representatives obtained by distributing only exponents of K. At 2,3,7 the normalized c is divisible and F is a unit for both targeted rows. Exactly one singleton is a unit there, so the full exponent of K must land in one pair. Keep the distributions matching the surviving square labels.

At a prime p=1 modulo 6 with p not dividing K, the affine chart enumerates all squares x,y,z of normalized singleton bases satisfying x+y+z=n and x³+y³+z³=m. Its pair sums are n−x,n−y,n−z. The original integral labels may share a common square scale from t², and labels are unordered. At a pole p=1 modulo 4, two integral pair sums reduce to opposite unit squares up to sign. Removing the p-power from the remaining pair determines its class from the product K, up to a sixth power. In a common-square orbit the extra pattern is (1,−1,−K). This exhausts the charts.

Of the 82 labels at (67961,8400), successively 54,18,12,4,2,0 survive primes 19,37,67,79,127,733. At (97795,48216), 27 labels become 18,6,2,0 at 31,37,43,73. A second affine enumeration loops directly over unordered pairs of squares. Two planted triples test the genuine sixth-power pattern, one with nonintegral rational coordinates at 13 and a nontrivial denominator chart. [Direct replay and controls](verification.txt)

~~~sh
python3 six.py 67961 8400 733 1,1,21663240801173305441
python3 six.py 97795 48216 73 1,7173360961,16603928401
python3 audit.py
~~~
