# Independent audit of the fixed-sum sextic pencil

Fix $s\in\mathbf Q$ and put

$$
  f_s(c)=G_s(c^2),\qquad G_s(U)=U^3+15s^2U^2+15s^4U+s^6+32.
$$

The smooth projective fibre $H_{s,N}$ has affine equation $32Nw^6=f_s(c)$. Setting $x=(s+c)/2$, the same fibre is $Nw^6=1+x^6+(s-x)^6$. Its points at infinity are included throughout. The case $N>0$ always has real points.

## A degree-six polynomial for every rational slope

If $U\in\mathbf Q$ is a zero of $G_s$, take $t=(s^2+U)/2, p=(s^2-U)/4$. Expanding gives $t^3-3p^2t=-1$, so $t\ne0$ and $(3/t,9p/t)$ lies on $E:Y^2=X^3+27$. We give the rank and torsion computation without relying on a database. Translate $X=u-3$ to obtain $Y^2=u^3-9u^2+27u$. Its 2-isogenous curve is $Y^2=v^3+18v^2-27v$. In the usual rational 2-isogeny descent the possible squareclasses are the signed squarefree divisors of the final coefficient. For the first curve the nonzero coordinate $u$ is positive since $u^2-9u+27>0$, and the rational 2-torsion gives the class of 27. Thus its image is $\{1,3\}$. The dual curve's image contains $-3$. If it contained $-1$, the associated homogeneous space would have coprime integers $m,n$, and an integer $l$, with $l^2=-m^4+18m^2n^2+27n^4$. Reduction modulo 3 forces $3\mid m$, after which the right side has 3-adic valuation exactly 3. Hence the second image is $\{1,-3\}$. The 2-descent rank formula gives $2^{\mathrm{rank}}=2\cdot2/4=1$. At the good primes 5 and 7 the group orders are 6 and 4, giving exactly $E(\mathbf Q)=\{O,(-3,0)\}$. It follows that $t=-1,p=0$, hence $s^2=t+2p=-1$. This excludes rational roots.

The cubic discriminant is $27648(s^{12}-11s^6-1)$. The second factor is a 3-adic unit for 3-integral $s$, with residue $-1$ or $1$. For $v_3(s)<0$ its valuation is $12v_3(s)$. Since $v_3(27648)=3$, the discriminant always has odd valuation. The cubic splitting group is consequently $S_3$. It also has a negative real root, by the signs at zero and at $-\infty$. The generator $U$ of its cubic field cannot be a square, by the embedding sending it to that negative root. Adjoining its square root has degree six. This proves irreducibility of $f_s$.

## Splitting groups and prime densities

The sextic group $H$ acts transitively on three pairs and surjects onto $S_3$. Its kernel $K$ consists of sign changes in the pairs and is an $S_3$-stable subspace of $\mathbf F_2^3$. A vector of weight one generates the full module, a vector of weight two generates the even subspace, and the vector of weight three generates the diagonal. These give all possibilities. The fraction of group elements fixing a root is the Chebotarev density of the unramified primes where $f_s$ has a linear factor.

| Kernel | Order of $H$ | Root-fixing fraction |
|---|---:|---:|
| Zero | 6 | $1/6$ |
| Diagonal | 12 | $1/3$ |
| Even subspace | 24 | $5/12$ |
| Full module | 48 | $19/48$ |

For trivial kernel the action is regular. In the other cases half of the lifts of a transposition fix the unpermuted pair pointwise, 3-cycles fix no point, and over the identity precisely $1/2,1,7/8$ of the lifts fix a point, respectively. The independent finite permutation enumeration in [checked-groups.txt](checked-groups.txt) checks every applicable subgroup. The table lists possible values under the group constraints. Realization of each row in this pencil does not follow from the enumeration. PARI confirms orders 12 at $s=0$, 6 at $s=1$, and 48 at $s=2,\dots,8$.

For every positive integer $s\ge2$ the cubic discriminant is positive and every cubic root is real and negative. Complex conjugation therefore gives the diagonal sign change, leaving only orders 12 and 48.

**All positive odd multiples of three give order 48.** Let $m=s^6+32$. Then $s^6<m<(s^3+1)^2$ and $m\equiv1\pmod 8$, and none of 2, 3, 5 divides $m$. The sixth powers modulo 5 are $0,1,4$. If the only possible odd valuation were at 11, the nonsquare $m$ would be 11 times an odd square, contradicting $m\equiv1\pmod 8$. Hence some $q\notin\{2,3,5,11\}$ has odd valuation in $m$. Substitution $s^6\equiv-32\pmod q$ makes $s^{12}-11s^6-1\equiv1375=5^3\cdot11\pmod q$. Thus the cubic splitting field at $q$ is unramified and the three reduced roots are distinct, precisely one being zero. In that unramified field the valuation of the zero-reducing root is the odd valuation of $m$, whereas the other roots are units. Square roots of the latter lie in an unramified extension since $q$ is odd. Tame inertia therefore flips only the first pair. The $S_3$ block action gives all three sign flips.

## Geometric monodromy

The total cover $f_s(c)=0\to\mathbf P^1_s$ is the projection of a smooth geometrically integral Fermat sextic $1+x^6+y^6=0, s=x+y, c=x-y$. There are no base points at infinity for this projection, since $x+y=0$ and $x^6+y^6=0$ at infinity force both coordinates zero. The cubic quotient is transitive on the three blocks. The simple zeros of $s^{12}-11s^6-1$ have a unique double root of the cubic and give transpositions on the blocks, so the projected geometric monodromy is $S_3$. Each of the six zeros of $s^6+32$ gives one ordinary double zero of $f_s$ at $c=0$, with all other roots simple. Its inertia flips just one pair, hence the geometric Galois group is the full wreath product. At each of the twelve other branch values the local monodromy consists of two disjoint transpositions, at opposite nonzero $c$. The two sets of branch values are disjoint. At infinity the six roots of the leading binary form are simple, as can also be seen from the six distinct Fermat points at infinity and the total degree six of the map. Thus there are exactly 18 branch values, all of order two. Riemann–Hurwitz gives genus $1+48(-2+18/2)/2=169$ for the geometric Galois closure.

## Fix the slope and count the locally soluble twists

Let $h_s(B)$ count positive integers $N\le B$ having points on $H_{s,N}$ over every completion, and let $\delta$ be the root-fixing fraction. Then $h_s(B)\asymp_s B(\log B)^{\delta-1}$.

Take a finite set $T$ of primes containing $p\le400$, primes dividing the discriminant or a coefficient denominator, and the divisors of $N_0=a^6+b^6$, where $s=a/b$ in lowest terms. This $N_0$ admits the rational point $x=s, w=1/b$. Away from $T$, primes with a linear factor of $f_s$ have a simple root, hence a local point for every twist by lifting the root itself to $w=0$. For any prime $p\notin T$ with no linear factor, local solubility is equivalent to $6\mid v_p(N)$. For necessity scale the two homogeneous coordinates $c,z$ to be integral and primitive. If the valuation were not a multiple of six the right side of $32Nw^6=f_s(c,z)$ would have to vanish modulo $p$. Then $z=0$ modulo $p$ would force $c=0$, and otherwise there would be a root. For sufficiency absorb the sixth-power factor and apply smooth good reduction and the genus-ten Weil bound.

For the upper bound the multiplicative indicator imposing only these conditions away from $T$ is bounded by one and is Frobenian on primes, of positive mean $\delta$. For the lower bound let $S$ consist of positive integers supported on the root-fixing primes outside $T$. Its indicator has the same prime mean. Both unweighted counts have order $B(\log B)^{\delta-1}$ by Loughran–Matthiesen, Lemma 2.8, which also gives positivity of the main constant. See [original paper, pp. 10–11](https://arxiv.org/pdf/1904.12845) and [Wirsing's original mean-value theorem](https://doi.org/10.1007/BF02280301).

Choose $M$ supported at $T$ so that $u\equiv1\pmod M$ implies $u\in(\mathbf Q_p^*)^6$ for every $p\in T$. For example, exponents $3,2,1$ work at $2,3,p>3$, respectively. The image of $S$ in $(\mathbf Z/M)^*$ is a finite group. For each image class $r$ fix $d_r\in S$ with class $r^{-1}$. For $n\in S$, the twists $N_0 n d_{n\bmod M}$ satisfy all the local conditions and have size at most a fixed multiple of $n$. The map has bounded fibres, since on each residue class the multiplier is fixed. This gives the lower bound with the same exponent without an assumption about how the semigroup is distributed among residue classes.

## Fix the twist and vary the slope

For any $p>400$ with $6\mid v_p(N)$, every integral slope has a local point, even if the specialization has singular reduction. Absorb the sixth-power factor in $N$. In smooth reduction the genus is ten and $p+1-20\sqrt p>0$. For singular reductions, the two discriminant factors above cannot vanish together for $p>400$. At $s^6=-32$ there is one double root and four simple roots. At $s^{12}-11s^6-1=0$ there are two doubles and two simples, since $G_s'$ has distinct roots when $s\ne0$ and $p>5$. In each case the Kummer cover is geometrically integral by the presence of a simple root. The normalization has genus 7 or 4, respectively, by Riemann–Hurwitz. There are at most four geometric preimages of singular points on the normalization, and $p+1-14\sqrt p>4$. This gives a smooth point and hence a lift in every case.

Only finitely many primes can constrain integer $s$. At each of them the set of locally soluble parameters in $\mathbf Z_p$ is closed by projectivity and compactness, and open away from the finite set of discriminant zeros by the implicit function theorem on a smooth fibre. Its boundary has measure zero, so finite unions of $p$-adic balls give inner and outer approximations with arbitrarily close measures. Applying CRT then proves existence of the natural density of locally soluble integer slopes. Its positivity for each of the 437 specified $N$ follows from the verified arithmetic progression.

## Numerical certificates and scope

Run from this directory with Python 3, SymPy and PARI/GP.

```sh
python check_groups.py
python check_progressions.py --gp gp
python check_small.py
```

The input files are [437 factorizations](../ternary-brauer-r8/factors.jsonl), [CRT certificates](../r10-linear-pencil/progressions.jsonl), and [small-slope certificates](../r10-linear-pencil/small.jsonl). The option `--gp gp` invokes PARI’s proving `isprime` test on all 1,152 distinct prime factors. The independent local verifiers reconstruct the numerator with $x+y=s$, recheck valuations at 2 and 3, enumerate finite-field projective smooth points at all the small unit primes, and check simple roots for every ramified prime. At 2 and 3 they find a numerator with the desired valuation whose normalized unit divided by that of $N$ is 1 modulo 8 or 9, respectively, which guarantees a unit sixth power over the respective local field. At large primes dividing $N$ to non-sixfold order, a simple root lifts at $w=0$, with an affine neighborhood of nonzero $w$ also available.

- [Progression verification](checked.txt) covers all 437 rows. It checks 874 wild, 1,251 restricted small-unit, 2,153 ramified and 30,996 universal small-unit claims. The largest verified CRT modulus has 43 digits.
- [Small-slope verification](checked-small.txt) independently checks all 437 witnesses, with 1,188 large-prime roots, 874 wild-prime cases, 32,247 small-unit cases and 965 small ramified cases. The minimum, median and maximum of the supplied slopes are 2, 480 and 226422.
- These slopes are certified examples. For zero-based row 5, $N=6329593792983266058522034$, the table records 39. The smaller value $s=18$ already works. The 2-adic point at infinity exists since $v_2(N)=1$ and $N/2\equiv1\pmod8$. The roots for 997 and 3174319856059812466661 are 187 and 1301115680780655738987. The other small-prime checks use the same verifier.

A rational point lifting to an original seed remains open.
