# A sextic completion would give a second independent elliptic point

For the remaining linked-sums curve, put
\[
 S=2451910157011021615957946,\quad D=2438846590886845507798417,\quad f=4853,\quad d=SD.
\]
We used $S-D=f^6$. Every rational point of $SU^6+DV^6=Z^6$ produces a point on
\[
 E':y^2=x^3+16d^2
\]
**independent of the known rational point**
\[
 P_0=\left(4d/f^4,\ 4d(S+D)/f^6\right).
\]
The entire rational saturation of $\langle P_0\rangle$, including torsion translates, is excluded. Independently, elementary 3-isogeny descent gives $\operatorname{rank} E'(\mathbf Q)\le4$. A linked completion would therefore require $2\le\operatorname{rank}E'(\mathbf Q)\le4$. The actual rank and existence of a linked completion remain unresolved.

## Map and finite group certificate

On $C:S u^3+D v^3=z^3$, the source imposes $(u:v:z)=(U^2:V^2:Z^2)$. The rational map
\[
 x=-4d\,uv/z^2,\qquad y=4d\,(Su^3-Dv^3)/z^3
\]
lands on $E'$ by the identity $(Su^3-Dv^3)^2=z^6-4d u^3v^3$. At any infinity of $C$ over a field of good characteristic not dividing $6d$, its image is the elliptic identity, since $uv\ne0$ and $x$ has a pole. The known cubic point $(1,-1,f^2)$ maps to $P_0$. The curve also has $T=(0,4d)$ of order three. Reduction at 5 and 7 gives group orders 6 and 12 respectively, bounding rational torsion by 6; neither prime divides the other order. Rational 2-torsion would require $x^3=-16d^2$, impossible from $v_{13}(d)=1$. Hence $E'(\mathbf Q)_{\mathrm{tors}}=\langle T\rangle$. The reduction of $P_0$ at 5 has order six, so $P_0$ has infinite order.

The good primes 5, 7, 19, 31, 41 give ambient group orders $6,12,27,21,42$, whose least common multiple is 756. For each prime and each $a,b\bmod p$ satisfying $Sa^6+Db^6=1$, the verifier forms the image of $(a^2,b^2,1)$ above. It includes the identity precisely when $-D/S$ is a sixth power modulo $p$, accounting for all projective points at infinity. It then tests every $n\bmod756$ for each torsion translate $nP_0+jT$.

| After prime | Number of residue classes for $j=0$ | $j=1$ | $j=2$ |
|---:|---:|---:|---:|
| 5 | 252 | 252 | 252 |
| 7 | 126 | 0 | 0 |
| 19 | 42 | 0 | 0 |
| 31 | 6 | 0 | 0 |
| 41 | 0 | 0 | 0 |

It remains to account for rational division points of $P_0$. Let $G$ be a primitive generator of the intersection of its rational line with the free Mordell–Weil lattice, so $P_0=kG+j_0T$. The following finite tests prove $\gcd(k,756)=1$.

| Prime divisor $\ell$ of 756 | Translation $j$ | Prime at which $P_0+jT$ is outside $\ell E'(\mathbf F_p)$ |
|---:|---:|---:|
| 2 | 0 | 5 |
| 3 | 0 | 5 |
| 3 | 1 | 5 |
| 3 | 2 | 7 |
| 7 | 0 | 31 |

For $\ell=2,7$ multiplication by $\ell$ is invertible on $\langle T\rangle$. For $\ell=3$ all three translates were checked. Thus if $Q=mG+jT$ were a point on the rational line, the invertibility of $k\bmod756$ would provide $n$ with $nk\equiv m\bmod756$. By adjusting its torsion translation, $nP_0+j'T$ would have the *same reduction as $Q$ at all five primes*. The empty final row excludes this. This proof uses small finite groups and no rank or unit-group computation. The [standalone PARI verifier](certificate.gp) checks the table independently of the Python elliptic arithmetic and preserves the planted positive rational solution $U=V=1/3,\ Z=1$ of $365U^6+364V^6=Z^6$. [Exact output](certificate.txt)

## Two 3-isogeny descents

Take $E:y^2=x^3-432d^2$. The two usual 3-descent maps have image orders whose product equals $3^{1+r}$ where $r$ is the common rank. The descent into $\mathbf Q(\sqrt{-3})^\times/\mathbf Q(\sqrt{-3})^{\times3}$ on $E$ is represented by $(y+12d\sqrt{-3})/8$. The dual descent on $E'$ into $\mathbf Q^\times/\mathbf Q^{\times3}$ is represented off its exceptional torsion point by $(y-4d)/8$. The derivation of the covering equations, the support bound, and the inert and split local tests are given in the [slope computation](../r9-survivor-points/README.md). [Cohen–Pazuki, Proposition 2.2 and §§3–4](https://arxiv.org/abs/0903.4963)

On the Eisenstein side the class number is one. Only the unit class and the seven split primes dividing $d$ can contribute independent factors, yielding $3^8=6561$ initial candidates including the unit twists. Testing primes $2,13,17,29,37,277,1409,7537$ rejects respectively $4374,1458,486,162,54,18,6,2$, leaving the identity as the only possible class. On the rational side all classes have support on the twelve prime factors of $d$. Let $e=v_p(d)\in\{1,2\}$ and $j=v_p(k)\bmod3$ for a class $k$. At a split prime $p\mid d$, comparing the valuations of the three terms of $v^3-k^2u^3=dk w^3$ shows that
\[
 e\log_3(k/p^j)-j\log_3(d/p^e)=0\pmod3,
\]
where $\log_3$ is any fixed cubic character written additively on $\mathbf F_p^\times$; use the representative $k$ with exponents $0,1,2$. Indeed exactly two normalized coefficient valuations coincide modulo three, and the ratio of their unit parts must be a cube. The program independently checks the unit-ratio test again on every retained class. The linear conditions leave 243 classes; all pass the necessary test at 3 used here. Thus $3^{1+r}\le243$, so $r\le4$. [Eisenstein classes](eisenstein.json) · [Rational kernel matrix and classes](rational.json)

There is also an index-three restriction for an independent-point search. A source image $R$ and the known point $P_0$ have identical rational 3-descent class $-dD$, as is immediate from the map on $C$. Thus $R-P_0$ lies in the image of the isogeny $E\to E'$. The triviality of the Eisenstein descent image implies every rational point on $E$ is itself in the image of the dual isogeny. Consequently
\[
 R=P_0+3Q,\qquad Q\in E'(\mathbf Q).
\]
At the good prime 19, direct enumeration of those $Q$ with $P_0+3Q$ in the sextic image permits only 81 of the 243 rational-side classes of $Q$. The other tested good split primes below 2000 add no restrictions to these 81. This addresses independent rational points without a cubic-number-field class or unit computation. [The 81 remaining labels](second-lift.json)

## Reproduction

Run from this directory. The finite proof of independence needs only PARI/GP. The descent checks use Python 3, SymPy and the sibling isogeny routines.

~~~sh
gp -q -f certificate.gp
python candidates.py
python rational_classes.py
python sieve.py
python lift_again.py
~~~
