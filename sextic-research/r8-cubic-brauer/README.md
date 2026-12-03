# The diagonal cubic's Brauer class on the sextic square locus

**For all 437 normalized residuals, the complete nonconstant Brauer group of the smooth projective diagonal cubic quotient gives no Brauer–Manin obstruction on the original sextic locus, even when combined with the three previously investigated quadratic classes.** For each residual a single finite place realizes all 24 simultaneous evaluations. This also proves that the cubic class itself varies on the sextic locus. The full Brauer group of the covering sextic surface has not been computed here, and the existence of rational points remains open.

## Published generator

Let $K=\mathbb Q(j)$ with $j^2+j+1=0$, and write $C_N$ for the smooth projective surface $X^3+Y^3+Z^3=NT^3$. Colliot-Thélène and Wittenberg, Proposition 2.1, prove that for noncube $N$ the quotient $\operatorname{Br}(C_N)/\operatorname{Br}(\mathbb Q)$ is cyclic of order three. Their generator is the corestriction

$$A=\operatorname{Cor}_{K(C_N)/\mathbb Q(C_N)}
\left(\frac{X+jY}{X+Y},\,N\right)_j.$$

Here $(\ ,\ )_j$ is the degree-three norm-residue symbol using $j$ to identify the coefficient groups. Their equation (2.1) records the minus sign on the symbol under the nontrivial conjugation $j\mapsto j^2$. Each input $N$ is a noncube because its certificate prime has valuation one. Proposition 4.6 of the same paper gives local surjectivity for the unrestricted cubic surface; our residue computation is needed for points whose cubic coordinates are squares. [Colliot-Thélène–Wittenberg, Proposition 2.1 and equation (2.1)](https://www.math.univ-paris13.fr/~wittenberg/troiscubes.pdf#page=3) · [ArXiv version](https://arxiv.org/abs/0911.3539)

Pull back under $(x:y:z:t)\mapsto(x^2:y^2:z^2:t^2)$ from $x^6+y^6+z^6=Nt^6$. The three earlier quaternion evaluations have arguments $y^2+z^2$, $x^2+z^2$, $x^2+y^2$ against $N$. Their construction and subgroup scope are described in the [previous calculation](../ternary-brauer-r8/README.md).

## Tame evaluation of the cubic class

For every input choose a prime $p>3$ with $e=v_p(N)$ coprime to 6. At our integral square-locus points take $x=t=1$ and write $\eta=(1+jy^2)/(1+y^2)$. Both $\eta$ and its conjugate are units at every chosen residue point. In the tame symbol for $(\eta,N)_j$ only the residue of $\eta^e$ contributes. We use cubic characters taking values $1,j,j^2$. Replacing the reciprocity convention by its inverse exchanges labels 1 and 2 uniformly at a place and does not affect the surjectivity conclusion.

- For $p\equiv1\bmod3$, the quadratic extension splits. Corestriction adds the two local invariants. Identification of $j$ with $j^2$ negates the second symbol. The resulting character is $(\eta/\bar\eta)^{e(p-1)/3}$, equivalently $\big((1+jy^2)/(1+j^2y^2)\big)^{e(p-1)/3}$.
- For $p\equiv2\bmod3$, the quadratic extension is unramified and inert, with residue field $\mathbb F_{p^2}$. The local invariant of the corestriction equals the invariant in the extension. The resulting character is $\eta^{e(p^2-1)/3}$. Its alternative expression is $(\bar\eta/\eta)^{e(p+1)/3}$, since conjugation is Frobenius. The denominator $1+y^2$ in $\mathbb F_p^\times$ disappears after cubing-character evaluation. The independent checker retains that denominator and checks both expressions.

The three quaternion signs are the Legendre symbols of the displayed unit arguments, since $e$ is odd. Every listed pair $(y,z)$ satisfies $1+y^6+z^6=0\bmod p$ with $z\ne0$. Hensel's lemma applied to the $z$ coordinate, whose derivative is $6z^5$, gives an affine point $1+y^6+z^6=N$ over $\mathbb Q_p$. All four evaluations are preserved because the arguments stay units with the certified residues.

## Finite certificates and consequence

Each record lists $N,p,e$ and 24 residue pairs. Index $8k+m$, counted from zero, denotes the cubic character $j^k$ and the three-bit quadratic sign mask $m$. Bits from the least significant refer to $y^2+z^2$, $1+z^2$, $1+y^2$; a set bit denotes a quadratic nonresidue. The generator found all patterns at one prime for each input. Of the 437 primes counted with repetition, 225 are inert and 212 split. In 104 cases a different place from the previous purely quadratic certificate was used. There are 388 distinct proven primes and 10,488 residue witnesses. [Residue certificates](joint.jsonl) · [Independent verification](audit.json)

For the first input, $N=131944506981915861938433$ and $p=13033379$. Taking $(y,z)$ equal to $(19,2708437)$, $(5,10443721)$ and $(89,9064103)$ gives three trivial quadratic signs and all three cubic values. The other 21 points in the record cover the other seven quadratic masks.

Local solubility of the sextic surface for these inputs was already established. Start with any adelic point and fix its components outside the designated place. The local image there covers $(\mathbb Z/2)^3\times\mathbb Z/3$, so its component may be replaced to cancel the four global invariant sums at once. This proves the claimed absence of an obstruction from their generated subgroup.

## Reproduce

From this directory, with Python 3 and PARI/GP installed, run

~~~sh
python3 generate.py --gp gp > /tmp/sextic-cubic-joint.jsonl
cmp /tmp/sextic-cubic-joint.jsonl joint.jsonl
python3 verify.py --gp gp
~~~

The generator reads the prior factor and mask tables. The verifier recomputes valuations and uses PARI's proving primality test on each distinct prime. Its finite-field arithmetic uses integer pairs in $\mathbb F_p[J]/(J^2+J+1)$, which also represents the split product without choosing a component. These operations are separate from PARI's point generator.
