# Rational fibers for the two-base linear seeds

For $F=A+B$ with coprime positive integers $A,B$, set $N=(F^6-A^6-B^6)/42^6$. The inputs are the [437 pairs](../two-linear/five-million.json) with $F\le5{,}000{,}000$ and everywhere locally soluble ternary residuals. The target here is an exact positive rational point on $X^6+Y^6+Z^6=N$. All denominators below refer to these normalized coordinates.

**First input.** For $(A,B,F)=(235298,75087,310385)$, the residual is $N=131944506981915861938433$. Each coordinate of any positive rational point must have reduced denominator at least **17**, independently of the denominators of the other coordinates. If any two coordinates have reduced ratio of height at most **300**, the common denominator of the three coordinates must exceed **300,095,681**. The smallest pair-ratio height surviving the necessary local tests is 55.

**All inputs.** If any two remaining bases have reduced ratio of height at most **50**, the common denominator must exceed **43,513,153** throughout the 437 inputs. One individual ratio passing the local tests is excluded at every denominator by a certified ideal-class obstruction. No positive rational point was found. Ratios or denominators outside these bounds remain possible.

## One coordinate fixed, the other two unrestricted

Write $Z=h/q$ in lowest positive terms. The exact range is $h^6<Nq^6$. For the first $N$ the marked primes $2,3,7$ cannot divide $q$, since three sixth powers of minimum negative valuation have a sum of negative valuation there. The prior [local analysis](../two-linear/README.md) accounts for cancellation of three units modulo 9. Thus the only denominators up to 16 are $1,5,11,13$. The remaining curve is $x^6+y^6=R=Nq^6-h^6$ in rational $x=qX,y=qY$.

There are 192,645 reduced values in the full real range. Of these, 9,467 pass the two-summand tests at 2, 3, 7, and 625 pass the tests at every prime through 400. Complete prime factorizations leave 283 binary curves locally soluble everywhere. For $p\equiv3\bmod4$, two unit sixth powers cannot cancel, so primes dividing $R$ must have valuation divisible by six and the remaining unit must be a sum of sixth powers modulo $p$. At 2 and 3 use the exact unit-sixth-power groups; at the other good primes use Hensel lifting. For good primes above 400 Hasse–Weil supplies a point on the smooth projective Fermat sextic. At primes $1\bmod4$ the curve has a nonsingular point at infinity that deforms to affine points. [Local table](coordinate-13.json)

Gaussian descent eliminates 253 of the 283. In coprime integer directions $u,v$, the Gaussian integer $u^3+iv^3$ is coprime to its conjugate away from the prime above two. Its norm is $R$ times a rational sixth power. The sixth-power-free part of $R$ therefore gives finitely many Gaussian coefficients $\delta$, up to conjugation choices and units, such that $u^3+iv^3=\epsilon\delta\gamma^6$. Projective modular residue tests eliminate every orientation in these cases. For the remaining 30, the coprime factors $(u^2+v^2)(u^4-u^2v^2+v^4)$ admit finitely many allocations of the sixth-power-free part of $R$. Each allocation is excluded by a congruence, a quadratic character at a coefficient prime, or the rank-zero curve $y^2=x^3-x^2+x$. The curve's only positive rational abscissa is 1, which forces equal bases when the quartic factor is a square. Each case rules out $R/2$ being a rational sixth power. [Descent details](../linear-seeds/README.md) · [Recorded allocations](coordinate-proof.json) · [Independent binary check](binary-audit.json)

## Two coordinates in a fixed ratio

For coprime $1\le a\le b$ put $H=a^6+b^6$. The projective equation is

$$Z^6+H T^6=N U^6.$$

Its physical solution has coordinates $(Z/U,aT/U,bT/U)$. For $p>3$, cancel sixth powers from the three coefficient valuations. At least two terms must tie for minimum valuation; hence two of the valuations of $1,H,-N$ must agree modulo six. When only two agree, for corresponding unit coefficients $a_0,b_0$, the residue $-a_0/b_0$ must be a sixth power modulo $p$. When all three agree the unit diagonal must have a nonzero projective residue. At 2 and 3 the verifier explicitly tests all primitive projective charts at powers up to 512 and 729 after reducing coefficient valuations modulo six. The tests are used only as necessary conditions.

Across all inputs, 92 of 338,238 pairs of a seed and ratio with $b\le50$ pass. On the first input alone, 6 of 27,398 ratios with $b\le300$ pass. [All inputs](ratios-all.json) · [First input](ratios-first.json)

## CRT and continued-fraction point recovery

Write $N=c^6N_0$ with $N_0$ sixth-power-free. Choose coprime positive $r,s$ in the ratio $Z:T$. A rational solution requires

$$r^6+Hs^6=N_0 u^6$$

for a positive integer $u$. Indeed a denominator of the rational sixth root on the right would have its sixth power dividing $N_0$. The physical normalized coordinates are $(cr/u,acs/u,bcs/u)$. Their common denominator is $u/\gcd(u,c)$.

Let $M$ be the product of the full prime powers in $N_0$ coprime to $H$. The equation makes $s$ a unit modulo $M$, so $r/s\bmod M$ is a sixth root of $-H$. Enumerate all prime-power roots, Hensel-lift, and combine them by CRT. For each residue $\zeta$, write $r=\zeta s-kM$. If $2rs<M$, then

$$\left|\frac{\zeta}{M}-\frac{k}{s}\right|=\frac{r}{Ms}<\frac1{2s^2}.$$

Also $\gcd(k,s)=1$. Legendre's continued-fraction theorem makes $k/s$ a convergent of $\zeta/M$. The program enumerates all such positive directions and tests an exact integer sixth root of $(r^6+Hs^6)/N_0$. Because $4H(rs)^6\le N_0^2u^{12}$, every positive $u$ satisfying $16N_0^2u^{12}<HM^6$ is covered. Dividing this bound by $c$ gives the reported conservative physical common-denominator bound.

For the first input the six curves yield 288 modular roots, 3,576 primitive directions, and no point. The smallest individual denominator bound is 300,095,681. For all 437 inputs the 92 curves yield 10,448 roots and 163,705 directions. Individual denominator bounds range from 43,513,153 to 74,329,772,507. The counts describe each search separately. [First reconstruction](reconstruction-first.json) · [All reconstructions](reconstruction-all.json)

## An obstruction in a quadratic ideal class group

The input $F=4863857$ and ratio $11:19$ give $d=11^6+19^6=48817442$ and $N=1893023381729205238385594419931=83\cdot4523\cdot5042562596339473050421259$. Both $d$ and $N$ are squarefree and coprime. In $\mathbb Q(\sqrt{-d})$, a point would make $\alpha=r^3+s^3\sqrt{-d}$ an algebraic integer of norm $Nu^6$, with $r,s$ coprime.

The ideals of $\alpha$ and its conjugate are coprime. A common prime outside $2d$ would force both $r$ and $s$ divisible by the same rational prime. At any $p\mid2d$ (all divide $d$ here), $p\mid r$ would give $v_p(r^6+ds^6)=1$, whereas $v_p(Nu^6)$ is a multiple of six. Hence primes over $2d$ do not divide $\alpha$. It follows that all exponents in its principal ideal are multiples of six except for one chosen prime over each of the three rational primes dividing $N$; the exponent at each chosen prime is 1 modulo six.

PARI certifies the class group as $C_{1128}\times C_4$, with unconditional certification returning 1. In the first cyclic factor the two prime classes above 83 have coordinates 648 and 480; those above the largest prime have coordinates 543 and 585. All four are divisible by three. The choices above 4523 have coordinates 55 and 1073, neither divisible by three. No choice can yield the principal class even modulo three. This excludes the curve at every denominator. [PARI commands](ideal-certificate.gp) · [Certified output](ideal-certificate.txt)

## Reproduction

The independent audits require Python 3, SymPy and PARI/GP. The project files reuse the local two-linear, linear-seeds and distinct-ratios programs rather than a remote service. Execute inside this directory.

~~~sh
python3 audit.py --gp gp
python3 binary_audit.py
python3 reconstruct.py ratios-first.json > /tmp/r8-first.json
cmp /tmp/r8-first.json reconstruction-first.json
python3 reconstruct.py ratios-all.json > /tmp/r8-all.json
cmp /tmp/r8-all.json reconstruction-all.json
gp -fq ideal-certificate.gp
~~~

The independent verifier recomputes the projective charts and the single-coordinate enumeration, and checks unconditional primality with PARI for 26,792 distinct factors. The positive controls include the genuine nonintegral point $(5,44,117)/5$ at $N=164634914$. The convergent enumeration additionally agrees with all 3,003 small-modulus brute-force direction tests. [Independent audit](audit.json)
