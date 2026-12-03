# Ordinary regulator of the real quadratic field

For the squarefree integer $S=2451910157011021615957946\equiv2\pmod4$, the certificate proves

\[
 R=\log\epsilon_0>120600094364,
\]

where $\epsilon_0>1$ generates the units of $\mathbb Z[\sqrt S]$ modulo sign. The proof includes units of either norm and uses no estimate from a class group calculation. The program uses only integers for the large field. [Certificate](../regulator.gp) · [Output](../regulator.txt)

## Ordinary principal cycle

Set $\Delta=4S$. For a primitive form $F=(a,b,c)$ write $J(F)=(a,(b+\sqrt\Delta)/2)$. For a principal ideal $J=(\lambda)$ set
\[
 d(J)=-\tfrac12\log|\lambda/\bar\lambda|\pmod R.
\]
This is independent of the generating element, and rational rescaling leaves it invariant. The initial reduced principal form is $F_0=(1,3131715285278,-55385073625)$. Its ideal is the ring, and its initial distance is zero.

For a reduced form put $P=b/2$, $Q=|a|$, $Q'=(S-P^2)/Q=|c|$. Its unsigned key is precisely $(Q,2P)$. The coefficient bounds checked by the program make its integer encoding injective on these pairs. The ordinary neighbor sends $Q\mapsto Q'$ and $P\mapsto Q'\lfloor(\sqrt S+P)/Q'\rfloor-P$. For $x=(\sqrt S+P)/Q'$ this sends $x\mapsto1/(x-\lfloor x\rfloor)$. The reduced inequalities give $x>1$ and $-1<\bar x<0$. Each reduced principal form has $x$ equivalent to $\sqrt S$ under $\mathrm{PGL}_2(\mathbb Z)$. In fact, taking a basis of its principal ideal gives that equivalence for $(P+\sqrt S)/Q$, and conjugation, negation and inversion give it for $x=-1/\overline{((P+\sqrt S)/Q)}$. The regular continued fractions are purely periodic in the reduced states. By Serret's common-tail theorem every such $x$ lies on this single periodic orbit. Its $P,Q'$, and hence $P,Q$, are uniquely determined by comparing the rational and irrational parts. [Serret's theorem](https://arxiv.org/abs/1301.5944)

The PARI neighbor has first matrix column $(0,-1)$ up to common sign. The matrix computation below gives its distance increment
\[
 s(P)=\tfrac12\log\frac{\sqrt S+P}{\sqrt S-P}
     =\log x+\tfrac12\log(Q'/Q)>0.
\]
For a whole unsigned cycle the second term telescopes. The product of the complete quotients over one least period is the fundamental unit of $\mathbb Z[\sqrt S]$, by the continued-fraction theorem for the Pell equations $u^2-Sv^2=\pm1$. Equivalently, this product is the large eigenvalue of the least period matrix. Its determinant is $(-1)^{\ell}$ for period length $\ell$. Thus an odd period returns to the unsigned starting key with reversed sign of $a$ and a norm $ -1$ unit. An even period gives the least norm $+1$ unit, with no norm $ -1$ unit. In both cases the sum is exactly $R$. As the successive increments are strictly positive, every reduced unsigned principal key occurs at precisely one position per regulator period. [Pell equation and quadratic infrastructure](https://pub.math.leidenuniv.nl/~stevenhagenp/ANTproc/01lenstra.pdf)

## Raw composition and the reduction offset

Ordinary Gauss composition of primitive forms satisfies
\[
 J(\mathrm{qfbcompraw}(F_1,F_2))=J(F_1)J(F_2)/g,\qquad
 g=\gcd(a_1,a_2,(b_1+b_2)/2).
\]
The integer $g>0$ removes the rational content of the product ideal. Consequently the raw product adds distances modulo $R$. This agrees with PARI 2.17.2, in which `qfrcomp0` adds the supplied Shanks distances before any requested reduction. [PARI manual](https://pari.math.u-bordeaux.fr/dochtml/html/Arithmetic_functions.html#qfbcompraw) · [PARI 2.17.2 source, src/basemath/Qfb.c](https://pari.math.u-bordeaux.fr/pub/pari/unix/pari-2.17.2.tar.gz)

For $M=\left(\begin{smallmatrix}p&q\\r&s\end{smallmatrix}\right)$ returned by `qfbredsl2`, the reduced form is $F'(X,Y)=F(pX+qY,rX+sY)$. Put $\beta=(b+\sqrt\Delta)/2$, $\gamma=ap+\beta r$, $\eta=aq+\beta s$. Expansion gives $N(\gamma)=aa'$ and $\eta\bar\gamma/a=(b'+\sqrt\Delta)/2$, the latter using $ps-qr=1$. Thus $J(F')=(a'/\gamma)J(F)$. For $t=2ap+br$ its signed distance correction is
\[
 e=\tfrac12\log\left|\frac{t+r\sqrt\Delta}{t-r\sqrt\Delta}\right|.
\]
Writing $d=|t^2-\Delta r^2|$, one has $\exp(2|e|)=(|t|+|r|\sqrt\Delta)^2/d$. Each giant checks $d>0$ and the upper bound obtained by replacing $\sqrt\Delta$ with $1+\lfloor\sqrt\Delta\rfloor$ is at most $2^{300}$. In the program's units $2K/\log 2$ this bounds the absolute shift by $300K$. This sign and factor of two also follow from `qfr5_rho` and `qfr5_dist` in PARI's source. [Matrix convention](https://pari.math.u-bordeaux.fr/dochtml/html/Arithmetic_functions.html#qfbredsl2)

## Integer bounds and coverage

Write $A=2^{48}$, $K=1024$, $h=\lfloor\sqrt\Delta\rfloor$, and $z=(\sqrt\Delta+b)^2/(\Delta-b^2)\ge1$. Each baby increment in program units equals $K\log_2 z$. The integers `u,v` enclose $Az$ using $h\le\sqrt\Delta<h+1$. After splitting off powers of two, `mu` is a normalized lower floor and `mv` a normalized upper ceiling. The table contains individually verified integers $T_j=\lfloor A2^{j/K}\rfloor$, $0\le j\le K$. The odd targets passed to `setsearch` cannot equal any even table entry. The lower index has $T_j<\mathrm{mu}$, unless clipped to $j=0$ where the bound follows from normalization. The upper index has $T_j\ge\mathrm{mv}$. Thus both logarithm bounds are outward. The short positive-term expansion for $2\operatorname{arctanh}(1/3)=\log 2$ certifies $693147/10^6<\log 2$.

Continue in program units, denoting the scaled regulator by $R_*$. Let $B$ and $g$ be the true baby-window endpoint and seed distance. There is no repeated baby key, so $0<B<R_*$. Every reduced principal position in $[0,B]$ is a stored key, because the baby list enumerates consecutive neighbors. The recorded intervals prove $g-300K>0$ and $g+300K<B$. For giants choose unfolded distances $x_0=B$, $x_j=x_{j-1}+g+e_j$, using the actual signed reduction offset in program units. Each giant remains reduced principal and $0<x_j-x_{j-1}<B$. If any giant first crossed $R_*$, it would land in $[R_*,R_*+B]$, have a stored key, and trigger the collision check. Thus at every successfully checked giant $x_j<R_*$. The program reports the conservative lower bound obtained from $x_j-B\ge B_{\rm lo}+j(g_{\rm lo}-300K)-B_{\rm hi}$. At $j=564910$, conversion back to natural logarithms gives the claimed strict bound.

The final human-readable source and the earlier fast run use the same constants, distance bounds, signed-matrix test, keys and loop ordering. The two explicit tiny-field controls and stronger exit assertions in the final script do not alter the target calculation. The last seven lines of the final output agree byte for byte with the entire fast output. SHA-256 of the audited [source](../regulator.gp) is `c3caf0d3b6168a463a332a89d57fb02b97156d894b691101eddbc9062299bf6d`. SHA-256 of the [final output](../regulator.txt) is `a78460c86a42ef0ec50dd8c1042e41a1b9e7995e06617402476c19970926c7e4`.

## Independent small-field controls

Run `gp -fq < regulator-controls.gp` in this directory. The sweep covers all 1,015 squarefree $m\equiv2\bmod4$ with $2\le m\le5000$, including 192 cases with a negative-norm fundamental unit and 823 with a positive-norm fundamental unit. Across all 20,128 neighbor steps it checks the baby interval and cumulative distance numerically at 78 decimal digits, and the exact product of complete quotients over each period against `quadunit`. On 4,060 raw products it checks the composition ideal identity by integer Hermite normal form and checks the signed matrix offset against PARI's extended-form reduction. These include 3,115 nonzero reduction shifts and 894 nontrivial rational content factors. All checks passed. [Control script](regulator-controls.gp) · [Output](regulator-controls.txt)
