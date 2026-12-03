# The cubic shape (2, 9, 16)

There are no positive rational \(F,U,E\) satisfying
\[
F^3=U^3+4833,\qquad E^6=9666U^3+6049168.
\]
Here \(4833=2^3+9^3+16^3\), and \(6049168=2((2\cdot9)^3+(2\cdot16)^3+(9\cdot16)^3)\). This excludes every common rational rescaling of this fixed three-term shape in the four-cube locus.

Set \(a=9666\), \(b=6049168\) and \(N=a^2b=565183178745408\). A solution gives the rational point \(Q=(aU,aE^3)\) on the curve \(\mathcal E:y^2=x^3+N\). Its rational rank is 1 by PARI two-descent. It has no rational 2-torsion, since \(v_{29}(N)=1\) precludes a rational cube root of \(-N\). By the Mordell–Weil theorem, \(\mathcal E(\mathbf Q)/2\mathcal E(\mathbf Q)\) has order two. An explicit point is
\[
G=\left(\frac{606610786546502208}{7742846064409},\frac{696831876894997375920711288}{21545220230286290173}\right).
\]
The rank calculation also checks the two-descent's cubic class-group and unit data with `bnfcertify`. [PARI computation](rank-one.gp) · [Rank verification](rank-one.txt)

Both 7 and 19 are primes of good reduction, so reduction is a group homomorphism. A rational point with nonintegral \(x\) at either prime reduces to the identity \(O\).

**Modulo 7.** The cubes are \(0,1,6\), and adding \(4833\equiv3\) sends them to \(3,4,2\). Thus \(U\) cannot be integral at 7, since integral \(U\) would force integral \(F\) and contradict the first equation. Because \(a\) is a unit there, \(Q\) reduces to \(O\). The points of \(\mathcal E(\mathbf F_7)\) are \(O,(1,0),(2,0),(4,0)\), so every double reduces to \(O\). Direct substitution shows that \(G\) reduces to \((2,0)\). The induced reduction map from the order-two rational quotient is therefore injective. The class of \(Q\) is zero, so \(Q\) is twice a rational point.

**Modulo 19.** If \(U\) had a pole, the equation \((E^2/U)^3=a+b/U^3\) would make the unit \(a\equiv14\) a cube modulo 19. The cubes are \(0,1,7,8,11,12,18\), excluding 14. Hence \(U,E\) are integral at 19 and \(Q\) reduces to an affine point. If \(U\equiv0\), then \(E^6\equiv b\equiv5\), while the sixth powers are \(0,1,7,11\). Thus \(x(Q)=aU\) is nonzero modulo 19. Doubling the twelve points of \(\mathcal E(\mathbf F_{19})\) gives only \(O,(0,7),(0,12)\). None can be the reduction of \(Q\), contradicting that \(Q\) is a rational double. [Finite checks](verify.py) · [Recorded output](verification.txt)

From this directory run `python3 verify.py` and `gp -fq -s 256M rank-one.gp` using PARI/GP 2.17.2. The number-theory calculation has no Lean kernel certificate.
