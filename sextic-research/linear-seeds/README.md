# Linear seeds for five sixth powers

Suppose three positive rational summands satisfy $F=A+B+C$ and $F^6=A^6+B^6+C^6+D^6+E^6$. Divide the linear triple by its rational common scale so $A,B,C$ are coprime positive integers and $F=A+B+C$ is an integer. **No such solution has normalized $F<235298=2\cdot7^6$.** The bound concerns the normalized linear triple. The search allows arbitrary positive rational $D,E$, hence arbitrary integer rescaling of all six entries.

The interval contains 67 distinct curves $x^6+y^6=N$ with positive real points and points over every $\mathbb Q_p$. None has a rational point. The smallest, up to permutations of $A,B,C$, is

$$119443=91518+26131+1794,\qquad N=\frac{119443^6-91518^6-26131^6-1794^6}{42^6}=2\cdot210959131600247603801.$$

## Why the search starts at 117650

For $p=2,3,7$, the two remaining bases $D,E$ are $p$-integral. If their minimum valuation were negative, the sum of their sixth powers would have negative valuation: at 3 and 7 there is no cancellation of two unit sixth powers, and at 2 two odd sixth powers add to 2 modulo 8. But this sum equals the integer $F^6-A^6-B^6-C^6$.

Use the full equation modulo 8, 9 and 7, respectively. At each prime exactly one of the five inputs is a unit and $F$ is a unit. Indeed every unit sixth power is 1 and there are at most five inputs, whereas if $F$ were a nonunit all inputs would be nonunits, contradicting primitivity of $A,B,C$. Since $F=A+B+C$, the exceptional unit belongs to this triple. In particular $D,E$ are divisible by 42 locally at the marked primes, and $N$ is an integer.

Let $U$ be the unit in the linear triple at 7. Then $7^6\mid F^6-U^6$ and $F\equiv U\pmod 7$. Dividing the difference by $F-U$ leaves a unit at 7, so $7^6\mid F-U$. In the interval $F<2\cdot7^6$, positivity forces $F-U=7^6$. Write $U=C$, $A+B=7^6$. The same argument at 3 gives $3^5\mid F-U_3$ by the lifting-the-exponent identity $v_3(F^6-U_3^6)=v_3(F-U_3)+1$.

Because $A+B=7^6$ is coprime to 6, the unique unit at each of 2 and 3 cannot be $C$. Thus $6\mid C$ and $7\nmid C$. Name the unique member of $A,B$ divisible by 3 as $A$. Then $7\mid A$ and $A+C=0\bmod243$. These rules generate every triple in the interval once. The independent auditor instead loops over $A$ in steps of 21 and solves for $C/6$ modulo 81.

## Local solubility and exact tables

The generator produced 1,162,381 triples. In 145,236 cases the normalized residual $N$ was integral. Of these, 2,544 passed the tests at 2, 3, 7, and 126 passed all primes up to 400. Factoring $N$ and checking the remaining bad primes leaves 67. All 67 are soluble over the reals since $N>0$.

- At $p=2$, remove multiples of six from $v_2(N)$. A remaining valuation of zero requires the odd unit to be 1 modulo 8, and a remaining valuation of one requires it to be 1 modulo 4. These conditions suffice because odd sixth powers run through $1+8\mathbb Z_2$. For valuation one, subtract the sixth power 1 before taking a sixth root.
- At $p=3$, the valuation is divisible by six and the unit is 1 or 2 modulo 9. The unit sixth powers are $1+9\mathbb Z_3$, so this condition also suffices.
- At odd $p\equiv1\bmod4$, $-1$ is a sixth power modulo $p$. To obtain affine points, choose a small nonzero $z$ and lift a simple root of $X^6=Nz^6-1$. At odd $p\equiv3\bmod4$, first remove the required valuation divisible by six. For $p>3$, every nonzero residue representable as a sum of two sixth powers lifts by Hensel's lemma. The tests enumerate all such residues through 400. Beyond 400 the smooth projective plane sextic of unit coefficient has genus 10 and at least $p+1-20\sqrt p>0$ points by Hasse–Weil. It has no point at infinity for these primes, so there is a nonsingular affine point.

The certificates include 580 nontrivial Lucas–Pratt primality certificates in addition to the base prime 2. They certify every factor of surviving $N$ and all 59 final obstructing primes. Every reported residue and factorization is reproduced offline by [audit.py](audit.py). The generator also checked direct positive integer-pair inversion on genuine sixth-power sums.

## Why the 67 curves have no rational point

For coprime positive integer representatives $u,v$ of two rational bases, $(u^6+v^6)/N$ must be a rational sixth power. Factor $u^3+iv^3$ in the Gaussian integers. Away from $1+i$, this number and its conjugate are coprime, since any common Gaussian prime divides both $2u^3$ and $2iv^3$. The prime above 2 has exponent zero or one according to parity. The ordinary prime factorization of $N$, with exponents taken modulo six, therefore determines a finite set of possible coefficients $\delta$ such that $u^3+iv^3=\epsilon\delta\gamma^6$. For each split prime choose one of the conjugate Gaussian factors. Gaussian units change signs and exchange coordinates, preserving the condition that both coordinates be cubes.

For 64 curves every $\delta$ fails one certified test. At a prime power $p^k$, reduce the possible primitive directions of $\gamma$ to $(1,t)$ or $(t,1)$ with $p\mid t$ in the latter chart. Scaling by a unit contributes a sixth power, which preserves cubeness of the coordinates. The auditor checks that the two coordinates of $\delta\gamma^6$ cannot simultaneously be cubes with at least one nonzero modulo $p$. The other certificate type uses an odd split prime $p\mid N$ with $p\equiv1\bmod12$. One projection of $\delta$ into $\mathbb F_p$ vanishes and the other equals $d\ne0$. Adding the projections of $u^3+iv^3$ shows that $d/2$ must be a cube modulo $p$, as all Gaussian units project to cubes. The certificate checks that its cubic character is nontrivial.

For the other three curves factor

$$u^6+v^6=(u^2+v^2)(u^4-u^2v^2+v^4).$$

The factors are coprime: a common odd prime would divide $3u^4$, but 3 does not divide $u^2+v^2$ for coprime $u,v$. The quartic factor is odd and has no prime factor 3. Every prime dividing it is $1\bmod12$, since $u/v$ has exact order 12 there. Thus the factors have forms $Bz^6,Cw^6$ with finitely many assignments determined by $N$. On each of the three curves there are two assignments. The one with $C>1$ fails the joint residue test modulo 64, 19, and 43 for $F=172195,194287,217597$ respectively. The auditor enumerates all pairs of residues, requiring at least one coordinate a unit.

The other assignment has $C=1$. If $u^4-u^2v^2+v^4$ is a square, write $s=u/v$ and $h^2=s^4-s^2+1$. Then $(s^2,sh)$ lies on $Y^2=X^3-X^2+X$. Its rational rank is zero and its torsion group is cyclic of order four generated by $(1,1)$, so $s=1$. This can be checked using the single PARI command below. A zero coordinate would make $N$ a rational sixth power, which its factorization rules out on every curve. There is no rational point at infinity because $-1$ is not a rational sixth power. The equal-base case requires $N/2$ to be a rational sixth power, contradicted by its certified factorization in all three cases. The same factor argument proves global insolubility of the example $F=119443$ directly, since neither prime divisor of its $N$ is $1\bmod12$.

## Reproduce

The compact audit requires Python 3, [the first-shell table](first-shell.json), and [the finite certificates](certificates.json). It uses no network or third-party Python packages.

~~~sh
python3 audit.py > /tmp/sextic-linear-audit.json
cmp /tmp/sextic-linear-audit.json audit.json
~~~

To recompute the elliptic group, run this in PARI/GP.

~~~gp
E=ellinit([0,-1,0,1,0]); print([ellrank(E),elltors(E)])
~~~

This returns rank bounds $[0,0]$ and the torsion generator $(1,1)$. [PARI elliptic-curve reference](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellrank)
