# A simultaneous cubic descent on the symmetric ternary sextic

For each of the 28 pairs $(A,B)$ in `cases.json`, put $N=(A+B)^6-A^6-B^6$. The smooth plane sextic

$$X+Y+Z=0,\qquad X^6+Y^6+Z^6=NW^6$$

has a point over every completion of $\mathbf Q$ and no rational point. The result excludes an arbitrary rational common scale for each fixed pair. It does not determine whether a positive five-to-one identity exists for any other pair or without this linear relation. The two cases $(567383616,963662959)$ and $(4058343,45455808832)$ already fail on their genus-one quotients, which are therefore two further counterexamples to the Hasse principle for plane cubics.

Run `python verify.py --gp /path/to/gp` from any directory with Python 3 and PARI/GP 2.17.2. The inputs, the field and finite-ring calculations, and all Python checks are included. The output consists of 28 exclusions and four successful planted points, in the order of `cases.json`. Each result gives the pair, the count after the first plane-cubic test, then counts after the successive conditions.

## Local solubility

Write $g(t)=t^6+(t+1)^6+1$. Its discriminant is $-2^6 3^7 11^3$. For every $p\le400$, the verifier checks an explicit local point. At 2 and 3 it finds an integer $t$ for which the valuation of $g(t)/N$ is divisible by six and its unit part is 1 modulo 8 or 9, respectively. At the other small primes either $g$ has a simple root, or a nonzero sixth-power value of $g(t)/N$ after removing any rational sixth power of $p$ from $N$ lifts by Hensel's lemma. At each larger prime occurring in $N$ to an exponent indivisible by six, PARI returns a simple root of $g$, which Python independently checks. The remaining primes above 400 have smooth reduction after scaling $W$. The genus is ten, so $p+1-20\sqrt p>0$ gives a smooth residue point. At the real place $g(0)/N>0$. Each local point projects to the plane cubic below via $(M,B',V)=((Y-Z)^2,X^2,W^2)$.

## One cube class

Let $f(t)=t^3+15t^2+15t+33$, choose a root $\theta$, and set $K=\mathbf Q(\theta)$. To avoid confusion with the seed $B$, write $B'$ for the denominator in the plane equation. With $C=32N$ the plane cubic is

$$F(M,B')=M^3+15M^2 B'+15M(B')^2+33(B')^3=CV^3.$$

Take coprime integers $M,B'$ with $V$ rational. Its norm formulation is $\operatorname{Norm}(M-\theta B')=CV^3$. The field has discriminant $-1188$, index $[\mathcal O_K:\mathbf Z[\theta]]=16$, class number one, and unit rank one. The program certifies the class group and units with `bnfcertify` and checks that each displayed prime-ideal generator generates its prime in the maximal order.

For odd $p$, a divisor of $(M-\theta B')$ must lie over the unique degree-one residue root $M/B'$ modulo $p$, since $p$ does not divide the index and $M,B'$ are coprime. Hence off 2, the nonzero valuation of its ideal modulo three, when present, is $v_p(C)\bmod 3$ at just one possible degree-one prime. At 2 we initially allow all valuations compatible with the norm. At other primes the valuations are zero modulo three. Principal generators of these primes, together with a fundamental unit, span every possible element class modulo cubes. The sign is a cube. In the other components over each support prime, $M-\theta B'$ reduces to $B'(M/B'-\theta)$, yielding the test marked by the plane count. A zero plane count excludes every point of that plane cubic. Its line at infinity would in particular require $C$ to be a rational cube.

For the higher sextic, test $M=m^2$, $B'=n^2$ with coprime $m,n$. At 3 the unique prime is totally ramified, and $\theta$ has valuation one. The norm valuation is congruent to one modulo six, forcing $3\mid m$, $3\nmid n$ and prime-ideal valuation exactly one. The program divides by the corresponding powers of $\theta$ and compares the unit classes modulo the rational ideal $(27)$. Enumerating $m,n$ modulo 81 suffices since changing a coordinate by 81 changes the unit after division by $\theta$ by an element of $(27)$. At the inert prime 7 each $m^2-\theta n^2$ is a unit. Enumerate primitive residues and compare cubic unit characters there. At the further good primes 5 and 19, test all projective $m:n$, including the pole. The unrestricted rational coordinate scale contributes one common cubic character across residue components. Components that reduce to zero are left unrestricted in this test.

## Three simultaneous images

For a rational solution take coprime integers $X,Y,Z$ with $X+Y+Z=0$, scaling $W$ by the same factor. They are pairwise coprime. Let $Q_X=(Y-Z)^2-\theta X^2$ and define $Q_Y,Q_Z$ cyclically. Each has norm $32(X^6+Y^6+Z^6)$. The identity underlying the simultaneous descent is

$$Q_X Q_Y Q_Z = 2(1-\theta)^2(X^6+Y^6+Z^6).$$

The verifier expands it in $K[X,Y]$. Exactly one base, say $X$, is even. Then $\gcd(Y-Z,X)=2$, and the two corresponding gcds at $Y,Z$ are one. Thus the three primitive classes are those of $Q_X/4,Q_Y,Q_Z$. Their product must equal the class of $(1-\theta)^2N/2$ in $K^*/K^{*3}$. Each coordinate of the three prime-ideal valuation vectors must therefore sum to the target valuation modulo three.

At the two primes above 2 the ramification degrees are $2,1$, and the valuations of $1-\theta$ are $5,1$. For the odd bases, subtracting two odd squares gives a multiple of eight, so the valuations of the primitive forms are $5,1$, or $2,1$ modulo three. At the even base the two primitive linear coordinates have opposite parity, giving zero at both places.

At each further good prime test the three normalized quadratic forms on the **same** projective pair $(X:Y)$, using the sixth-power constraint and the prescribed division by 4 at the even base. Their three cubic characters share one rational scale. The computation also enforces the unit character of their product wherever available. All projective points and the chart at infinity are included. When $p\mid N$ to an exponent nonzero modulo three, with $p\nmid 6\operatorname{disc}(K)$, a projective source point must reduce to a root of $g(X/Y)$ with $Y$ a unit. For these inputs the field splits at such primes. Each component that vanishes has valuation $v_p(N)\bmod3$ by the norm, and the remaining components retain their nonzero cubic characters. The nonzero target classes never require a logarithm of zero in the finite fields.

For $(413512128,1281079961)$ there are 27 possible single classes. The ideal-product condition gives 81 triple candidates with the two odd bases unordered. The places 2, 19, 83 and 8863 reduce these counts to 9, 3, 1 and 0. For the other 27 seeds the certificate exhausts their available triples earlier.

## Positive controls

The four planted pairs are $(1,4),(2,5),(5,8),(4,7)$. For each $(a,b)$, the verifier replaces $N$ by $42^6(a^6+b^6+(a+b)^6)$, so $(X,Y,Z,W)=(a,b,-a-b,1/42)$ is a known point. It independently computes each of that point's three classes by exact ideal valuation and a good-prime character nontrivial on the fundamental unit. It checks that the actual ordered triple, with the odd bases identified up to exchange, survives every stage. All four pass the same support, wild, product, good-prime and ramified-prime tests used for the exclusions.
