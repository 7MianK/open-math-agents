# Descent on free scales of positive Fermat pairs

Fix a coprime positive integer direction $U:V$ and put $H=U^6+V^6$. The pair $(U,V)$ gives a rational point on its Fermat cubic; this calculation allows its common scale to vary freely and the third coordinate to vary independently. For any seed $N$, a solution in this direction gives
\[
H t^6+z^6=N,\qquad v=(z/t)^3,\qquad v^2+H=Nw^6,\quad w=1/t.
\]

**For the first seed $N=131944506981915861938433$, every ratio of two coordinates of a positive rational solution must have primitive height greater than 300.** Here height of $U/V$ means $\max(U,V)$ after reduction. Previous elementary local tests show that of all directions of height at most 300 only $28:55,85:88,101:191,193:218,226:235,259:260$ could lift. The calculation here eliminates all six at every denominator, using good primes and primes of $N$ alone, after global class enumeration. Permuting the coordinates proves the bound for all three pair ratios. [Local census](../sextic-fibres-r8/ratios-first.json)

For the full set of 437 seeds, the earlier height-50 census leaves 92 seed–direction pairs. The quadratic-element classes eliminate 59 of these for all rational scales and denominators. The explicit covering equations eliminate three more, for a total of **62 excluded pairs and 30 surviving pairs**. Previously a single one of the 92 pairs had an ideal-class obstruction and the others had bounded reconstructions. [Original 92 pairs](../sextic-fibres-r8/ratios-all.json) · [Stage totals](audit.json) · [Class survivors](wild3.jsonl) · [Covering results](lifts.jsonl)

## Global classes

Write $H=d h^2$ with $d$ square-free, and $\alpha=v+h\sqrt{-d}$ in $K=\mathbf Q(\sqrt{-d})$. Its norm is $Nw^6$. We enumerate $\alpha$ modulo $K^{\times3}$. Every direction in both input lists has $d\notin\{1,3\}$, so the units in this imaginary quadratic field are $\pm1$ and both are cubes.

Outside the primes over $2HN$, negative valuations of $v$ are multiples of three because $v$ is a rational cube. For an integral $v$ the ideals of $\alpha$ and $\bar\alpha$ cannot share a prime there, since their difference is $2h\sqrt{-d}$. The norm equation then forces all ideal exponents outside the listed primes to be multiples of three.

At a prime $p$ write $\nu=v_p(N)$ and $\delta=v_p(H)$. A ramified prime has exponent $\nu\bmod3$; an inert prime has exponent $\nu/2\bmod3$ and needs even $\nu$. At a split prime write $\kappa=v_p(2)+\delta/2$. The two valuations are either equal at or below $\kappa$, or their minimum is $\kappa$. In the second case their residues mod three are $\kappa,\nu-\kappa$ in either order. For the equal case include $(\nu/2,\nu/2)$ when $\nu$ is even, with the earlier unit refinement at odd primes: if the equal valuations are strictly smaller than $\kappa$, the unit parts of the two branches agree, requiring the unit part of $N$ to be square. The equal-at-$\kappa$ possibility already requires $\nu-2\kappa\equiv0\bmod6$.

For each resulting ideal $I$ solve $[I]+3[J]=0$ in the complete ideal class group of $K$, enumerating all solutions for $[J]$. Generate $I J^3=(\beta)$. The resulting list covers every admissible $\alpha$ up to a cube. PARI certifies the quadratic class groups with `bnfcertify`. The class enumeration adapts the previously pooled quadratic-element method to $H,N$ directly. All extracted elements have triples $(a,b,t)$ representing $(a+b\sqrt{-d})/t$. [Global enumeration](descent_ratio.py) · [Earlier method](../r9-survivor-genus2/elements.py)

## Finite tests on the representatives

* At good primes through 500, enumerate those $v\bmod p$ which are cubes and satisfy $(v^2+H)/N\in\mathbf F_p^6$, with zero included. Compare $\alpha$ and $\beta$ in the multiplicative group modulo cubes. At a split place with a vanishing component the other component is a unit, so its class and the norm $N$ determine the missing class. For $v$ at a pole the class is trivial, and the norm requires $N$ to be a sixth power modulo $p$. At an inert place use the cubic character in $\mathbf F_{p^2}$. If a representative cannot be directly reduced at a given prime, retain it there.
* At split $p\mid N$ with $p\nmid6H$, $p\equiv1\bmod3$ and $6\nmid\nu$, $v$ must be a unit and $v\bmod p=\pm h\sqrt{-d}$. Indeed, if $v$ had negative valuation, then $v_p(v^2)$ would be divisible by six. If $v$ were divisible by $p$, its norm would be a unit. Both possibilities contradict the valuation of $Nw^6$. In one component $\alpha$ is a unit of residue $\pm2h\sqrt{-d}$. The valuation and angular component on the other branch follow from the norm. Signs are cubes. The script computes both exact component valuations for each $\beta$ using a lifted root of $-d$, and compares angular components modulo cubes. [Split-prime test](ramified.py)
* At an odd $p>3$ dividing $d$ the two terms $v$ and $h\sqrt{-d}$ have distinct valuation parity in $K$. Thus $\alpha$ is its leading term times a principal unit, which is a cube. Norm valuations and the unit sixth-power character determine which of the classes $1,h\sqrt{-d}$ are possible. [Ramified-coefficient test](coeff.py)
* At $3$ the smooth quadratic algebra is either split or unramified inert, since primitive $U,V$ imply $3\nmid H$. The cube class of a unit is detected modulo nine. At nonzero positive or negative $3$-adic valuation of $v$, divisibility by three of this valuation fixes the local class to $h\sqrt{-d}$ or $1$. At unit valuation $v\equiv\pm1\bmod9$. In the inert case both unit classes follow by arithmetic in the unramified quadratic ring modulo nine. In the split case the unit branch is known modulo nine and the other branch follows by the norm. For any unramified extension of $\mathbf Q_3$, every principal unit congruent to one modulo nine is a cube by the $3$-adic logarithm on $1+3\mathcal O$. [Wild-prime test](wild3.py)

The residue files record the indices of representatives left in each case. A surviving representative need not lift to a rational solution. The planted nonintegral triple $(5,44,117)/5$ for $N=164634914$ gives the literal element $117^3+\sqrt{-(5^6+44^6)}$ in the certified list, surviving all stages. The audit additionally verifies 50 element classes constructed from ten explicit positive sextic identities and five equivalent representatives each, including nonintegral local representatives. [Exact planted classes](case-0-5-44.json) · [Audit](audit.py)

## Constructive recovery from each remaining element

Write $\beta=(A+B\sqrt{-d})/t$ for one of the remaining classes. A rational point gives $\alpha=\beta\gamma^3$ with $\gamma=(x+y\sqrt{-d})/s$, where $x,y$ are coprime integers and $s$ is a nonzero rational number. Define the integer cubic forms $R,I$ by
\[
(A+B\sqrt{-d})(x+y\sqrt{-d})^3=R(x,y)+I(x,y)\sqrt{-d}.
\]
Put $e=\sqrt[3]{(A^2+dB^2)/(t^2 N)}$, checked to be rational for every class. Exactly three rational-power conditions remain on $x:y$:
\[
  R/t\text{ is a cube},\qquad I/(ht)\text{ is a nonzero cube},\qquad
  e(x^2+d y^2)\text{ is a square}.
\]
The imaginary condition determines $s^3=I/(ht)$. The real condition makes the normalized real component $v=R/(t s^3)$ a rational cube. By taking the norm of $\alpha$, the third condition gives $(H+v^2)/N=(e(x^2+d y^2))^3/s^6$, a rational sixth power. Conversely these conditions recover a positive lift when $v\ne0$, since even powers allow the third coordinate to be taken positive. The program checks the original sextic identity on exact rational coordinates.

At a prime power $p^k$, the necessary forms can be integralized by testing $t^2 R$, $(ht)^2 I$ and $\operatorname{num}(e)\operatorname{den}(e)(x^2+d y^2)$. Remove common powers $p^3$ from cubic forms and powers $p^2$ from the quadratic form before reducing. Enumerate the two disjoint projective charts $(x:1)$ and $(1:p y)$. Together the checks modulo $125$ and $729$ empty 16 further representatives, fully excluding three more pairs. The remaining 30 pairs have 106 surviving representatives.

For each representative, combine permitted residues at good small primes in an affine chart $x/(y+kx)$. Select only primes where the permitted projective set avoids $y+kx=0$. The combined residue $r\bmod M$ must satisfy $x\equiv r(y+kx)\bmod M$. For primitive coordinates and $2|x(y+kx)|<M$, the integer $(r(y+kx)-x)/M$ over $y+kx$ is a continued-fraction convergent of $r/M$ after choosing the denominator positive. This recovers all $|x|,|y|\le\lfloor\sqrt{(M-1)/(2(1+|k|))}\rfloor$, as well as some directions outside the box. The per-cover guaranteed bounds range from 5,682 to 14,623,222. These are heights in the element-cover coordinate $x:y$. All 450,349 tested directions, counted by occurrence across the 106 representatives, failed the sextic identity. The planted nonintegral point is recovered separately through both of its surviving conjugate representatives. A verifier checks all per-cover CRT roots and evaluations and compares the signed reconstruction against exhaustive enumeration in 18,225 small tests. [Recovery code](lift.py) · [Recorded searches](lifts.jsonl) · [Audit](lift-audit.json)

## Reproduction

The scripts use Python, SymPy and PARI. The GP binary is configured in the imported [descent module](../r9-survivor-genus2/descent.py). To regenerate the representative files rather than reuse the supplied ones, work in a new copy of the directory with the `case-*.json` files omitted. Then run the following commands.

~~~sh
python descent_ratio.py control
python descent_ratio.py all
python descent_ratio.py first
python ramified.py > ramified.jsonl
python coeff.py > coeff.jsonl
python wild3.py > wild3.jsonl
python audit.py
python lift.py > lifts.jsonl
python lift_audit.py
~~~
