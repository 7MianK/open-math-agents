# Two summands adding to the sixth-power target

Impose $F=A+B$ on two positive bases. Scale $A,B$ to coprime positive integers and set $K=F^6-A^6-B^6$. Completing the equation means representing $K$ by three positive rational sixth powers. Once the marked-prime conditions below hold, this is equivalent to representing the integer $N=K/42^6$.

- Exactly **437** primitive unordered pairs with $F\le5{,}000{,}000$ have a residual soluble over every completion of $\mathbb Q$. The first is $(A,B,F)=(235298,75087,310385)$. [Complete table](five-million.json)
- No pair in that range has an integral representation of $N$. Through $F\le2{,}000{,}000$ the exact search also excludes every reduced common denominator at most 16. Arbitrary larger denominators remain open. [Integral search](exact-5m.json) · [Additional denominators](exact-2m.json)
- Independently of the height bound, fixing the three remaining bases to a common positive rational scale times a primitive ratio triple with entries at most 10 gives 172 shapes. Elliptic rank and torsion exclude **108 shapes at every height and denominator**, including $(1,1,2)$ and $(1,1,3)$. [Curve results](ratio-curves.jsonl)
- An explicit infinite progression gives primitive pairs with everywhere locally soluble residual. A separate elliptic construction gives an exact square in a quartic factor at bases exceeding $10^{12}$. A rational three-sixth-power completion remains unknown.

## Complete local test

For $x^6+y^6+z^6=N$ in $\mathbb Q_p$, remove a common power of $p$ from the three coordinates until their minimum valuation is zero. Write $e=v_p(N)$ and $u=N/p^e$.

At 2, one, two or three unit sixth powers contribute 1, 2 or 3 modulo 8. The exact possibilities are

$$e\equiv0\bmod6,\quad u\equiv1,3\bmod8;\qquad\text{or}\qquad e\equiv1\bmod6,\quad u\equiv1\bmod4.$$

At 3, one, two or three units contribute 1, 2 or 3 modulo 9. Three units therefore have combined valuation one. The exact possibilities are

$$e\equiv0\bmod6,\quad u\equiv1,2\bmod9;\qquad\text{or}\qquad e\equiv1\bmod6,\quad u\equiv1\bmod3.$$

For sufficiency subtract zero, one or two unit sixth powers and take a sixth root of the remaining unit. The unit sixth powers are $1+8\mathbb Z_2$ and $1+9\mathbb Z_3$, respectively. A zero coordinate in these congruences may be replaced with a sufficiently small nonzero sixth power.

For $p>3$, a nonzero solution to $x^6+y^6+z^6=0\bmod p$ gives every scalar over $\mathbb Q_p$: multiply the target by a sufficiently large sixth power of $p$, lift the nonzero solution by Hensel, then divide out the scaling. The smooth projective Fermat sextic has genus 10, so beyond 400 it has at least $p+1-20\sqrt p>0$ points by Hasse–Weil. For smaller $p$, divide by a nonzero coordinate and test whether $-1$ is a sum of two sixth powers. The only primes without a primitive zero are **7, 31, 67, 79, 139 and 223**. At these primes $e$ must be divisible by six. The unit $u$ must be 1, 2 or 3 modulo 7. At 31 every unit except 15, 23, 27, 29, 30 works. At the remaining four primes every unit works. Direct enumeration and ordinary Hensel lifting give sufficiency. Positive $N$ admits positive real points.

## Pair enumeration and exact recovery

At 2, 3, 7 the three original remaining bases are locally integral since a negative minimum valuation could gain at most one in the sum. Counting units among all five terms modulo 8, 9 and 7 forces $F$ to be a unit and exactly one summand to be a unit. Because $F=A+B$, the latter must be $A$ or $B$. Thus $42^6\mid K$. For the unit $U\in\{A,B\}$ at a given prime, $7^6\mid F-U$ at 7 and $3^5\mid F-U$ at 3, by factoring $F^6-U^6$ at 7 and lifting the exponent at 3. The two divisible bases must differ while $F\le3^5 7^6$. Assign the 7-divisible one to $A$ and the 3-divisible one to $B$. Moreover $v_7(A)$ is divisible by six since $v_7(K)=v_7(A)$ and at most three unit sixth powers cannot cancel modulo 7.

Through five million the generator obtained 99,572 coprime candidate pairs after the parity checks. Of these, 11,253 have integral normalized residual, 746 pass the tests at 2, 3 and 7 on $N$, and 437 pass every place. An independent enumerator loops over the other base first and checks the residue sets directly. [Audit](audit.json)

For each $N$ and specified reduced common denominator $d$, search $x^6+y^6+z^6=Nd^6$ with $0<x\le y\le z$. The largest base has $(Nd^6/3)^{1/6}\le z\le(Nd^6)^{1/6}$. At each sieve modulus retain a $z$ class only when $Nd^6-z^6$ is a sum of two sixth powers modulo that modulus. For each surviving $z$ apply the one-sixth-power sieve to $y$ over its exact interval and check the integer sixth root for $x$. For $d=1$, 81,580 largest bases survived the first sieve; the second eliminated all. Through two million the 55 rows were also tested at $d=5,11,13$. Every other denominator through 16 is divisible by 2, 3 or 7 and contradicts the valuation criterion for the integral $N$. The audit recovers 220 planted integral triples and $(5^6+44^6+117^6)/5^6=164634914$. [Search](search_pairs.py)

## Unbounded constructions

Let $B=75087$ and $A=235298+4347784494491248521091584\,t$ for every integer $t\ge0$. The pairs are primitive because the step is divisible by $B$. For each of the eight exceptional primes, the step is also a multiple of $p^{v_p(K_0)+j_p}$, where $K_0$ is the residual at zero, $j_2=3$, $j_3=2$, and the other $j_p=1$. The integer polynomial $K$ preserves the valuation and required unit residues along the progression. All remaining primes admit every scalar. [Verification and examples](family.json)

For an exact intermediate, set $Q=6(A^4+B^4)+15AB(A^2+B^2)+20A^2B^2$. Then $K=ABQ$. With $s=(A-B)/F$, $8Q/F^4=s^4+16s^2+31$. A square $Q/6$ corresponds to $v^2=3(s^4+16s^2+31)$. It maps to $y^2=x^3+48x^2+279x$ by $(x,y)=(3s^2,3sv)$. On this rank-one curve take $7P$ for $P=(3,36)$. Recovering the rational $s$ gives

$$A=21937882322519,\quad B=5915170152480,\quad Q/6=675617905012531644312170761^2.$$

Both inputs are nonzero modulo 7, excluding the full lift for this particular point. [Exact verification](illustration.gp)

## Uniform exclusions for fixed ratios

For ratio triple $(c,d,e)$ put $\sigma=c^6+d^6+e^6$. A point requires $K=\sigma T^6$. Set $s=|A-B|/F$. The case $A=B$ contradicts parity. For $0<s<1$,

$$32K/F^6=(1-s^2)(s^4+16s^2+31).$$

For $h$ the squarefree part of $2\sigma$, the right side times $h$ must be a rational square $v^2$. The maps $(X,Y)=(h(1-s^2),hv)$ and $(X',Y')=(31h(s^{-2}-1),31hv/s^3)$ give points on the elliptic curves

$$Y^2=X^3-18hX^2+48h^2X,\qquad (Y')^2=(X')^3+78h(X')^2+1488h^2X'.$$

The first chart requires $1-X/h$ to be a rational square in $(0,1)$ and the second requires $31h/(31h+X')$ to be such a square. PARI computes unconditional rank bounds on each curve and its rational 2-isogenous companion. For each zero upper bound the program enumerates the full torsion group and tests the square condition. [Curve implementation](ratio-curves.gp) · [PARI documentation](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellrank)

A further factor test uses $K=ABQ$. For $p>3$ dividing one input, $Q\equiv6$ times the fourth power of the other input modulo $p$, so a prime can divide only one of $A,B,Q$. Away from 11, a prime $p>3$ dividing $Q$ must make 33 a square modulo $p$: setting $u=A/B+B/A$ gives $Q/(AB)^2=6u^2+15u+8$, of discriminant 33. At 3 the divisible input has valuation at least five, so $v_3(Q)=1$. These facts distribute the sixth-power-free part of $\sigma$ among $A,B,Q$; at 2 the sieve allows every valuation split consistent with the total modulo six. Applying congruences to all 11,997 assignments for the 172 shapes leaves 190. In 189 the quartic factor must be exactly six times a sixth power. Four planted factor assignments verify that the sieve keeps positive controls. [Factor test](ratio-descent.py) · [Recorded assignments](ratio-descent.json)

## Reproduction

The searches require Python 3 with SymPy. The elliptic calculation also requires PARI/GP.

~~~sh
python3 regions.py 5000000 > /tmp/two-linear-pairs.json
cmp /tmp/two-linear-pairs.json five-million.json
python3 audit.py
python3 family.py
python3 search_pairs.py five-million.json --denominators 1
python3 search_pairs.py five-million.json --max-f 2000000 --denominators 5 11 13
python3 ratios.py --gp gp --bound 10 > /tmp/two-linear-curves.jsonl
gp -fq illustration.gp
~~~
