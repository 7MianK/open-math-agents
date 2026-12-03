# Twenty locally soluble genus-46 fibres without rational points

Fix $N=131944506981915861938433$. For each of the twenty slopes $s=a/b$ in the table below, the projective fibre
\[
 b(U^3+V^3)=aW^3,\qquad U^6+V^6+W^6=N Z^6
\]
has **no rational point**. Each has local points everywhere by the [separate local certificates](../r9-slope-map). Thus these are twenty failures of the Hasse principle on fixed fibres of the first ternary sextic surface. Rational points at other slopes on that surface remain an open question.

All twenty global exclusions use the same computation of the 2-Selmer group of an elliptic quotient. They work without rational generators or conjectural analytic ranks. The first program records explicit quartics and specializing points. A second program independently reconstructs every saved local mask in Fermat coordinates, using quadratic characters. [Complete quartics and local certificates](all-local-selmer2.jsonl) · [Independent audit and positive control](selmer-audit.json)

## Elliptic quotient and descent

Write $ab^2=d h^3$ with $d$ positive cube-free. Away from $W=0$, put $u=bU/(hW)$ and $v=bV/(hW)$, so $u^3+v^3=d$. The Fermat cubic has Weierstrass model $E_d:Y^2=X^3-432d^2$, with rational transformations
\[
 X=\frac{12d}{u+v},\quad Y=\frac{36d(u-v)}{u+v},
 \qquad
 u=\frac{36d+Y}{6X},\quad v=\frac{36d-Y}{6X}.
\]
If $W=0$ at a rational point on the original fibre, $U=-V\ne0$ and $2U^6=NZ^6$. This is impossible because $v_{103}(N)=1$. The projective computations below also include the points of the Fermat quotient at infinity at every test prime.

PARI/GP 2.17.2, via $\texttt{ell2cover}$, returns a basis of the everywhere locally soluble 2-covering classes of $E_d$. A rational point has **one** global Kummer label in this basis. A label is recorded as an integer whose binary digits select basis elements, least significant bit first. For each basis element the output gives an integral quartic $y^2=H(t)$ and the cover map
\[
 (t,y)\longmapsto \bigl(A(t)/y^2,\ B(t)/y^3\bigr).
\]
The three lists in the certificates are coefficients of $H,A,B$ in ascending degree. The verifier checks $B^2=A^3-432d^2H^3$ coefficient by coefficient. Completeness of the basis and its interpretation as 2-coverings use PARI's documented unconditional 2-descent; the polynomial identity alone would not prove completeness. [PARI/GP elliptic curves manual, ell2cover](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ell2cover)

At each good prime in the certificate $p\nmid6dab hN$, a saved pair $(t,y)$ has $y\ne0$ and $H(t)=y^2\bmod p$. The unit derivative $2y$ ensures this finite point lifts to a local point on the cover, even if the displayed quartic has poor reduction elsewhere. Its image therefore represents the localized Selmer class in $E_d(\mathbf F_p)/2E_d(\mathbf F_p)$. The image of every rational quotient point with the same global label belongs to this same coset. Sums of the specialized basis labels give the cosets for all global labels.

The first verifier enumerates $E_d(\mathbf F_p)$, its subgroup of doubles, and the cosets that can satisfy the fibre equation. For a finite point $(X,Y)$ a projective triple on the Fermat cubic is
\[
 (U,V,W)=\bigl(h(36d+Y),\,h(36d-Y),\,6bX\bigr).
\]
It keeps the point when $(U^6+V^6+W^6)/N$ is a sixth power modulo $p$, including zero. At the elliptic identity the Fermat triple is $(1,-1,0)$, giving the test $2/N$. These formulas cover finite points with $X=0$ too. Labels incompatible with the local cosets are removed.

The independent verifier instead starts with affine pairs satisfying $x^3+y^3=a/b$ and $(1+x^6+y^6)/N$ a sixth power in the finite field. It adds *all* appropriate projective points with $W=0$, then maps back to the elliptic curve. It computes Kummer signatures from every rational root $e$ of $X^3-432d^2$: the character at an ordinary point is the Legendre symbol of $X-e$, at $(e,0)$ it is the symbol of $3e^2$, and at infinity it is $+1$. These are the usual 2-descent characters from the divisor $2(e,0)-2O$. In particular they are homomorphisms and vanish additively on doubles. The two calculations obtain the same allowed global labels, prime by prime. [Local group enumeration](selmer_sieve.py) · [Fermat-coordinate and character audit](verify_selmer.py)

| Slope | Primes successively reducing the global 2-Selmer labels to the empty set |
|---|---|
| 562059/227752 | 11, 43 |
| 241371/373184 | 5, 11 |
| 371709/524104 | 67, 127 |
| 361413/161896 | 37 |
| 992079/145432 | 13, 67, 127, 199, 211, 379, 13033379 |
| 342657/743744 | 13 |
| 605747/397880 | 11 |
| 208557/727160 | 13 |
| 791443/408856 | 67 |
| 3087/390248 | 5, 31 |
| 797305/524104 | 97 |
| 481417/688744 | 13, 157, 181 |
| 24696/794275 | 73 |
| 541648/440069 | 11, 61, 67, 73 |
| 562536/526505 | 67 |
| 159152/90641 | 73, 139 |
| 784784/671525 | 31, 211 |
| 60368/389297 | 5, 73, 127 |
| 651357/676712 | 5, 11 |
| 828688/977357 | 67, 73 |

For example the slope $241371/373184$ has just two labels. Only label zero is possible at 5, only label one at 11. For $992079/145432$, the six small primes leave only label 11. The good elliptic reduction prime $q=13033379$ divides $N$ to order one. A projective lift on the original fibre must reduce to an affine Fermat point at $q$: if $W=0$, the sixth-power sum is $2U^6\ne0$ at every Fermat infinity, and valuation zero cannot equal $1\bmod6$. At an affine point, writing $c=x^3$, the congruence is $c^2+(s-c)^2=-1$, so $c=(s\pm\sqrt{-s^2-2})/2$. The verifier takes **all** cube roots of $c$ and $s-c$, specializes the four quartic basis elements, and computes all Kummer signatures. The allowed labels are $0,1,4,5,8,9,12,13$, which exclude 11. Reduction gives a necessary condition here: integrally normalized Fermat coordinates have integral sixth-power sum, so if it were a unit it could not equal $N$ times a sixth power even allowing a nonintegral local $Z$.

## Positive test and reproduction

For the planted control use $N=6^6+3^6+2^6=47449$ and $s=35/216$. The point $(U,V,W,Z)=(2,3,6,1)$ gives affine coordinates $1/3,1/2$ and corresponds to $(84,-252)$ on $E_{35}$. The verifier checks the rational sixth-power equality exactly. The intersection over the sixteen designated good primes retains label 1. This test exercises a genuine nonzero Selmer label, nontrivial denominators, and the sixth-power lift.

From this directory, with Python 3, SymPy and PARI/GP installed:

~~~sh
python selmer_sieve.py 900 > /tmp/first-seed-selmer.jsonl
cmp /tmp/first-seed-selmer.jsonl all-local-selmer2.jsonl
python verify_selmer.py
~~~

The saved certificate is independently checkable with the second command-line program. Recreating the 2-Selmer bases in a different PARI version could permute the basis or give different quartic representatives.

## Parallel rank calculations and rational points

Among the 112 initial slopes surviving the preliminary local tests, $\texttt{ellrank}$ gave bounds $[0,0]$ for 37, $[1,1]$ for 55, $[0,2]$ for 18, and $[1,3]$ for 2. All 112 $\texttt{elltors}$ results are trivial. The PARI documentation gives unconditional upper bounds from 2-descent and the Cassels pairing. The twenty everywhere locally soluble examples include nine of these PARI rank-zero cases. For $605747/397880$ the cube-free parameter is $d=12735830675$, with raw result $[0,0,0,[]]$. As an additional torsion check the good primes 11 and 17 give group orders 12 and 18: cubing is bijective at both primes. The resulting torsion-order bound is 6. The 2-division equation $X^3=432d^2$ has no rational solution by its 67-adic valuation. The 3-division equation requires $X=0$ (negative $Y^2$) or $X^3=1728d^2$ (again impossible at 67). Thus this quotient consists only of the identity over $\mathbf Q$. The rank-one conclusions for $541648/440069$ and $651357/676712$ are each $[1,1,2,[]]$. A basis point on either curve was not obtained. [Raw PARI results](pari-3s.jsonl) · [PARI rank documentation](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellrank)

An additional 3-isogeny descent gives rank zero for seven of the original $[0,2]$ cases, including $481417/688744$. On the rational 3-torsion curve $Y^2=X^3+16d^2$ the map from $(Y-4d)/8$ lies in $\mathbf Q^\times/\mathbf Q^{\times3}$ with support on primes dividing $d$, since the conjugate factors differ by $d$ and their product is a cube. A class $k$ must have $v^3-k^2u^3=dk w^3$. On $E_d$ the descent map comes from $(Y+12d\sqrt{-3})/8$, whose difference with its conjugate is $3d\sqrt{-3}$ and whose norm is a cube. The Eisenstein integers have class number one. The norm condition eliminates inert and ramified prime valuations modulo three; split primes outside $3d$ have cube valuations from the coprime conjugate factors. Hence classes are products of an Eisenstein unit modulo cubes and powers of $\pi/\bar\pi$ over split primes dividing $d$. With $\omega=(-1+\sqrt{-3})/2$, write such a class as $\beta=(m+n\omega)/L$. The required cubic is the coefficient-of-$\omega$ equation in $\beta(u+v\omega)^3$, namely $nu^3+3(m-n)u^2v-3muv^2+nv^3=3dLw^3$. At split primes this is diagonal in the two conjugate embeddings. At an inert prime dividing $d$ the reduction of $\beta$ must be a cube: if both $u,v$ were divisible by this prime, the valuation $v_p(d)=1$ or $2$ would contradict primitivity. Otherwise the reduction of $\beta(u+v\omega)^3$ lies in $\mathbf F_p^\times$, whose elements are cubes for $p\equiv2\bmod3$. At 3 the program only discards classes failing a necessary primitive congruence modulo 27. Both sets therefore bound the images from above; the product of the **actual** image orders is $3^{1+\mathrm{rank}}$. For $d=30329752417=251^2\cdot481417$ the undismissed sets have sizes 3 and 1. [3-isogeny computation](isogeny.py) · [Per-slope results](isogeny.json) · [Cohen–Pazuki, Proposition 2.2 and Theorems 3.1, 4.1](https://arxiv.org/abs/0903.4963)

For the 10 positive- or undetermined-rank quotients associated to the twenty locally soluble fibres, a separate direct search of 36 diagonal ternary cubic covers found no nontrivial point with two specified absolute coordinates at most 1,250,000. On other initial candidates, the cover $49i^3+733j^3=51529k^3$ gave $(-16851,4103,-1528)$ and an explicit non-torsion point on $E_{1850767093}$ where PARI's first rank run had returned no point. Two additional quotient points were found by PARI. Their exact rational lifts and the positive control are recorded in [point-lifts.json](point-lifts.json). Three rank-one subgroups pass local saturation tests at 2, 3, 5 and 7; all their possible exponents modulo 5040 are eliminated by the sextic condition. These three slopes were already locally excluded elsewhere. This search found no positive rational solution of the original sextic equation.

Supplementary computations can be reproduced with $\texttt{python pari_ranks.py 3 5}$, $\texttt{python isogeny.py}$, $\texttt{python make_covers.py}$, and a C++17 build of [cover_search.cpp](cover_search.cpp) taking the height as its only argument and [local-covers.txt](local-covers.txt) as standard input.
