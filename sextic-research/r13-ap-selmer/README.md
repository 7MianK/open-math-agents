# Paired elliptic 2-descent on 3,821 arithmetic-progression targets

The two elliptic quotients exclude a positive progression at every height for 3,666 of the 3,821 target triples in the [reverse search](../r12-ap-reverse/README.md). The remaining 155 retain a pair of necessary Selmer labels. The independent [sixth-power descent](../r13-ap-cubic/) removes all of these except entry 45, with
\[
 (F,A,B)=(33827,19490,3906),\qquad N=16829761372931924273.
\]
No point lifting to a five-to-one equality has been found. The five planted source points below test the actual labels of the known rational points through every local squareclass filter.

## An exact global compatibility test

Put \(s=d/z\), where \(0<d<z\), and
\[
 H(d,z)=(z-d)^6+z^6+(z+d)^6=Nw^6.
\]
The two maps have abscissas \(X_1=2Ns^2, X_2=3N/s^2\) and ordinates \(Y_1=2N^2(w/z)^3, Y_2=3N^2(w/d)^3\). The curve equations are \(Y_j^2=N^3 f_j(X_j/N)\), where
\[
 f_1(T)=T^3+30T^2+60T+12,\qquad f_2(T)=T^3+30T^2+90T+18.
\]
They are irreducible, with corresponding roots \(r\) and \(6/r\) in the same totally real cubic field \(K\) of discriminant 366228. The three conjugates of \(r\) are negative. For a rational source point the two Kummer classes \(g,h\) in \(K^*/K^{*2}\) must satisfy
\[
 (X_1-Nr)(X_2-6N/r)=(-3/r)((X_1-Nr)/s)^2.
\]
Thus \((-3/r)gh\) must be a square in the entire cubic field, and \(g\) must be totally positive. For each quotient PARI gives a basis of its full 2-Selmer group as quartics \(y^2=Q(t)\) with \(X=A(t)/y^2\). For each basis member we verify the exact coefficient identity in \(K[t]\)
\[
 A(t)-N\theta Q(t)=c(1+ut+vt^2)^2
\]
with \(\theta=r\) or \(6/r\). The constant \(c\) represents its Kummer class. Each global label is a bit mask indexing products of these constants. We test products by exact number-field square recognition. Every descendent cubic class-group and unit computation passes full `bnfcertify`. [Global test](filter.gp) · [PARI cover specification](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ell2cover)

## Local restrictions and pairing

For \(p\nmid 6\,\mathrm{disc}(f_1)\), take a primitive pair locally. At \(e=v_p(N)>0\) the denominator \(z\) is a unit, since otherwise \(H\equiv2d^6\) and \(1\le e<6\). Then \(2s^2\) reduces to a degree-one root \(a\) of \(f_1\). At every nonmatching prime above \(p\), \(X_1-Nr\) has parity \(e\bmod2\) and normalized unit squareclass \((N/p^e)(a-r)\). At the matching prime, its squareclass is that of \(f_1'(a)\), by dividing the elliptic equation by \(X_1-Nr\) and observing that the other factor is \(N^2\) times a unit reducing to the derivative. This also treats an exact torsion specialization. At a good prime not dividing \(N\), we enumerate all projective directions where \(H/N\) is a sixth power in the residue field, count zero as a sixth power, and include the direction at infinity when \(2/N\) is a sixth power. We test the characters at every residue-field factor by the same derivative rule. If the cubic is irreducible at a good prime, its finite elliptic group has odd order and we skip that prime. [Local calculations](refine.gp)

At 2 and 3 there is one prime of ramification index three. The norm of \(b=2d^2-rz^2\) is \(4H\), so its valuation upstairs is at most 3 at 2 and at most 1 at 3, since a primitive pair gives \(v_p(H)\le1\). Consequently its local squareclass is determined by projective charts modulo 16 and 27 respectively. At 2 a congruence modulo 16 changes \(b\) by a multiple of the twelfth power of the maximal ideal, so the ratio lies in \(1+\mathfrak p^9\), a subgroup of the squares. The argument at 3 requires only that the ratio be congruent to one modulo the maximal ideal. The rational sixth-power valuation and unit tests use modulus 8 at 2, and 9 at 3. The direct Kummer class equals \(Nb\) modulo squares after removing the denominator \(z^2\). [Wild-prime calculation](wild.gp)

The rational Kummer image lies in the radical of the Cassels pairing on the 2-Selmer group. For every matrix used we checked that the initial reduced quartics in PARI 2.17.2's rank algorithm match the coefficients and order of the entire distinct Selmer basis, verified matrix symmetry and alternation, and recomputed its radical over the two-element field. A quotient of rank zero and trivial torsion independently excludes every point with positive finite abscissa.

| Test | Newly excluded | Remaining |
|---|---:|---:|
| Global compatibility and signs | 2,782 | 1,039 |
| Valuation parity above primes dividing the twist | 314 | 725 |
| Odd local unit characters and good primes through 97 | 217 | 508 |
| Rank zero and trivial torsion | 242 | 266 |
| Local restrictions at 2 and 3 | 4 | 262 |
| Cassels radical | 107 | 155 |

Entry 2893 is particularly relevant to the independent sixth-power calculation. Its reciprocal-quotient pairing has rows \((0,1,0),(1,0,1),(0,1,0)\). The radical consists of labels 0 and 5. Its locally allowed pairs are \((1,2)\) and \((2,4)\). [Pairing computation](pairing.py) · [Exact matrices and surviving masks](final.jsonl)

## Seed 45 and the additional cubic quotient

The two bielliptic quotients leave only the global pair \((1,2)\) on seed 45. Their unconditional rank upper bounds are one and two, respectively. Squaring the projective coordinates also gives the plane cubic \(2U^3+30U^2V+30UV^2+3V^3=NW^3\), whose Hessian map lands on \(Y^2=X^3-3391N^2\). Its 3-isogenous companion has constant coefficient \(10173(3N)^2\). For the standard 3-isogeny maps the norm-cube classes in \(\mathbb Q(\sqrt{-3391})\) and \(\mathbb Q(\sqrt{10173})\) control the rational images. At a nonsplit prime, the norm already forces the class valuation to vanish modulo three. At any split prime with unequal conjugate valuations, their minimum is the valuation of twice the coefficient of the square root in \(Y+k\sqrt D\). Hence only split primes dividing \(2k\) can contribute nonzero valuation residues. The certified quadratic class groups have orders 37 and 1, respectively. The imaginary field only requires a choice at 2 and has no units modulo cubes. The real field requires a choice at 740945129 and one fundamental unit modulo cubes. Its nine possibilities reduce to three on the local binary-cubic coverings modulo 1024. This yields an unconditional rank upper bound of two on both Mordell curves; neither has rational 3-torsion. The explicit nontrivial class of the image of the plane cubic survives. [Source and inverse](../r13-ap-geometry/README.md) · [Two quadratic descents](hessian.py) · [Survivors](hessian.json)

## Reproduction

Use Python 3 and PARI/GP 2.17.2. The Python drivers recognize a GP path in the environment variable `GP`. The stored `census.jsonl`, `refined.jsonl` and `final.jsonl` record all rows entering their respective stages. The first three drivers resume an existing output file. For a full recomputation use a fresh copy without those three generated files. The older quadratic-descent helper used by `hessian.py` also requires its adjacent project directories and SymPy.

~~~sh
python batch.py
python refine_batch.py
python pairing.py
gp -fq -s 128M controls.gp
python control_pairing.py
python hessian.py
~~~

The inputs \((d,z,w)=(1,2,1),(1,8346,5),(15473,42459,43),(1,1,1)\) give the exact label pairs \((2,1),(3,7),(2,7),(3,1)\), respectively. In each case the control recomputes the actual Kummer images from rational coordinates before checking their survival. The fourth is a boundary test, and the middle two use nonintegral normalized coordinates. A fifth planted point with \((d,z,w)=(2948,3955,1)\) lies in labels \((3,5)\). Its reciprocal 2-Selmer group has eight elements, and the Cassels radical consists exactly of 0 and 5. The actual plant realizes its unique nonzero radical label. [Pairing control](control-pairing.json) [Control calculation](controls.gp) · [Recorded controls](controls.txt)

### Search on the unrestricted cubic of entry 45

The ordinary plane cubic \(2U^3+30U^2V+30UV^2+3V^3=NW^3\) has no point with \(\max(|U|,|V|)\le 3\cdot10^{13}\) in primitive coordinates. Both signs of \(W\) and either sign of \(U/V\) were allowed. Because \(N=740945129\cdot22713910537\) is squarefree, \(\gcd(U,V)=1\) in primitive projective coordinates, and \(V=0\) is impossible. Scale to \(V>0\). At each prime dividing \(N\), \(V\) is a unit and \(U/V\) is a cubic root. The first prime has three roots and the second has one. The three corresponding full CRT lattices contain 320,860,153 vectors in the signed rectangle. An independent floor-sum agrees with each reduced-lattice count. Thirteen prime filters leave 357 primitive candidates, and exact signed GMP cube roots eliminate all of them. The same search recovers the planted triples \((U,V,W)=(1,1,1)\) for twist 65 and \((-37,8,5)\) for twist 1262. This bound is for points on the whole cubic, including those with no square-coordinate lift to the sextic. [Lattice enumeration](plane_lines.py) · [Exact tests](plane.cc) · [Output](plane.log) · [Independent counts](plane_audit.py)

~~~sh
g++ -O3 -std=c++17 plane.cc -lgmpxx -lgmp -o /tmp/ap-plane
python plane_lines.py 30000000000000 | /tmp/ap-plane
python plane_audit.py
~~~
