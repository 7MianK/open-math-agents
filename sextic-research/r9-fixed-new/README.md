# Live fixed-field, fixed-sum candidate for seed 3

**The normalized residual is $N=4290108527655447713747049=3\cdot19\cdot75265061888692065153457$.** This is zero-based index 3, arising from $F=560881=117649+443232$ and $42^6N=F^6-117649^6-443232^6$. The new genus-31 curve fixes $d=541977$ and $X+Y=7/8$. It has points over every completion. Its quartic elliptic quotient has rank two, and both reciprocal elliptic quotients have rank one. The separate cyclic cubic quotient has a Jacobian of unresolved rank. No rational point on the complete genus-31 curve has been found. [Machine-readable handoff](candidate.json)

This is the original candidate record. The following round excluded the full plane cubic and the complete genus-31 source. [Global obstruction](../r10-cubic-norm/README.md)

## Exact equations

With $c=8(X-Y)$, $Z=8W$, and $a=7,b=8$, put
\[
 f(u)=u^3+735u^2+36015u+8506257 .
\]
The source requires $32NZ^6=f(c^2)$ and $R^2=541977[49(49+3c^2)^2+32\cdot8^6]$. A positive solution additionally has $|c|<7$ and $Z\ne0$. The original normalized coordinates are $(X/W,Y/W,1/W)$.

The primitive planted triple $(2,5,8)$ gives $X=1/4$, $Y=5/8$, $T=X^3+Y^3=133/512$ and $T^2+2=541977/512^2$. For these coordinates the original equation requires
\[
 W^6={92611\over374875403291236561824168804352}.
\]
The numerator is $37\cdot2503$ in lowest terms, so this particular pair cannot lift. All $nP+j(0,0)$, $0\le n\le60$, $j\in\{0,1\}$, were also checked by exact rational arithmetic, modulo simultaneous sign. Of those group points, 30 lift to the intermediate quartic with nonzero $c$ and eleven give positive pairs. None gives rational $W$. The largest numerator of $c$ among the positive pairs has 4,594 digits. [GP search](seed3-points.gp) · [Output](seed3-points.txt)

## Local and rank certificates

The local witness table covers 538 finite places, comprising all primes at most 3,844 and all remaining bad primes. At good primes above this bound Hasse–Weil for the smooth genus-31 curve gives a point. There is an open positive real locus. The verifier checks the factorization of the seed, primality of all marked places and every local argument or simple-root lifting condition. [Witnesses](everywhere-541977-7-8-3.json) · [Verifier](verify.py) · [Genus and bad-prime derivation](../r9-fixed-field/README.md)

The quartic maps to $E:y^2=x^3+Bx^2+Cx$ with $A=9da^2$, $B=6da^4$ and $C=Ad(a^6+32b^6)$. Its planted point is $P=(2151106713,-1554467150655468)$, and PARI verifies $P$ is nontorsion and $\operatorname{rank}E=2$. One independent point was returned. Write $K=32N$, $q=a^6+32b^6$. The reciprocal quotients of $K(Z^3)^2=f(c^2)$ have models
\[
 y^2=x^3+15a^2 K x^2+15a^4K^2x+qK^3,\qquad
 y^2=x^3+15a^4Kx^2+15a^2qK^2x+q^2K^3 .
\]
PARI returns $[1,1]$ as the rank bounds for each, with trivial rational torsion. The number field used by each descent has discriminant $-42565928063508$; its class group and units were certified via `bnfcertify(bnfinit(pol,1))`. The quartic's descent fields were also certified. [GP certificate](case9.gp) · [Results and minimal models](case9.txt)

The additional plane cubic is $32N V^3=f(U)$, with $U=c^2$, $V=Z^2$. Its Jacobian has minimal model
\[
 y^2=x^3-195856808293643659477224826156171632989672794794124107002782677 .
\]
The rational torsion is trivial and its root number is $-1$. A general PARI two-descent exceeded a 96 MB stack. The root number alone gives no unconditional determination of the rank. The two reciprocal rank computations and the quartic rank calculation succeeded; the latest verification and point search have finished. [Cyclic-model derivation](case9.gp) · [Attempt records](live-9.log)

## Scope and reproduction

The generator considered primitive positive triples $1\le x<y\le9$, $1\le z\le9$, with $d$ the square-free kernel of $(x^3+y^3)^2+2z^6$. It retained 287 distinct pairs $(d,(x+y)/z)$ outside the nine fields previously explored. After necessary modular and seed-prime tests, 33 candidate pairs remained. Six had an explicit nontorsion quartic point and rank lower bound one on both reciprocal elliptic curves. For one of those six the full local routine supplied all witnesses. The other five are recorded without a certified assertion of insolubility at the place where that routine failed to find a witness. [Candidate census](candidates-9.json) · [Rank screening](ranks-9.json) · [Full local attempts](live-9.json)

From this directory, using Python, SymPy and PARI:

~~~sh
python short.py 9
python triage.py 9
python live.py 9
gp -fq -s 256M case9.gp > case9.txt 2> case9.err
gp -fq -s 64M seed3-points.gp > seed3-points.txt 2> seed3-points.err
python verify.py
~~~

To resume this exact candidate, [candidate.json](candidate.json) contains the source coefficients, elliptic models, assigned seed and latest bounds. The cubic Jacobian's rank, an independent second quartic generator, and the full sextic lifting condition remain open. The scripts and their inputs are local to this workspace.
