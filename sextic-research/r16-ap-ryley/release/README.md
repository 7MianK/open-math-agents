# The two square classes in Ryley's three-cube formula

For every rational $q\ne-1,-1/2$ the ratio
$$
 \frac{q^3-3q^2+1}{q^3-3q^2-6q-2}
$$
is never a nonzero rational square whenever it is defined. At $q=-1/2$ the ratio equals one. This follows by determining all rational points on one genus-two curve.

A consequence concerns a possible direct construction for the five-versus-one sixth-power problem. Start with three positive rational sixth powers, with sum $N$, and attempt to write $N=F^6-A^6-B^6$ by applying Ryley's rational three-cube formula to $N$. For $h\in\mathbf Q^*$ put $q=(3Nh^3-1)/2$. The three coordinates of Ryley's formula are
$$
 (X,Y,Z)=\frac{(q^3-3q^2+1,\;-q^3+3q^2+6q+2,\;3q(1+2q))}
                    {3h(q+1)^2}.
$$
Direct expansion gives $X^3+Y^3+Z^3=N$ and $X+Y=3Nh^2/(q+1)^2>0$. To obtain one positive square and two negative squares, $X$ and $Y$ must therefore have opposite signs. Their negative ratio would be a nonzero rational square, which the theorem excludes. The value $q=-1/2$ would require $Nh^3=0$ and $q=-1$ gives a pole. This rules out every choice of $h$, triple and scale in this direct formula. Further secant constructions on the cubic surface and the unrestricted sixth-power equation remain open. [Ryley's identity in modern notation](https://doi.org/10.1090/S0025-5718-07-01947-3)

## The genus-two curve

The square-ratio condition gives
$$
 s^2=(q+1)(q^2-4q-2)(q^3-3q^2+1).
$$
Set $x=-9/(q+1)$ and $y=81s/(q+1)^3$. The smooth projective model $C$ is
$$
 y^2=f(x)=(x^2+18x+27)(x^3+27x^2+162x+243)=A(x)B(x).
$$
Its complete set of rational points is $\infty,(0,\pm81),(-18,\pm81)$. In the $q$-coordinate they lie over $-1,\infty,-1/2$ respectively.

Write $J=\operatorname{Jac}(C)$, $P=[(0,81)-\infty]$, $Q=[(-18,81)-\infty]$ and let $T$ be the rational two-torsion class defined by the quadratic factor. The two irreducible factors give $\#J(\mathbf Q)[2]=2$. Put $\theta_i$ for their two respective residue classes of $x$ in the étale algebra $L=\mathbf Q[x]/A\times\mathbf Q[x]/B$. In the standard odd-degree hyperelliptic two-descent $P$ has coordinates $(-\theta_1,-\theta_2)$. The corresponding entries for $Q$ are $-18-\theta_i$. For $T$ they are $(-B(\theta_1),A(\theta_2))$; at a root of $A$ one replaces the vanishing factor by $f'$ and the other factor by the negative derivative $-A'$. [Stoll's two-descent over local and global fields](https://doi.org/10.4064/aa98-3-4)

The square classes of $P$ and $T$ are independent. For the upper bound, a Selmer element lies in the kernel of the norm on $L^*/L^{*2}$ and has even valuation outside 2 and 3 since the model has odd degree and discriminant supported there. Both factor fields have class number one, certified by PARI's full `bnfcertify`. Their 2,3-units modulo squares have combined dimension nine. The norm condition leaves 64 of the 512 representatives. The real local image has size four: the five real roots give three real ovals, and real points in the three positive intervals realize the four-element subgroup of signs after addition. This leaves 16 candidates.

At each of 2 and 3 both factor polynomials stay irreducible. The local rational two-torsion has order two, and $\#J(\mathbf Q_p)/2J(\mathbf Q_p)$ is 2 at 3 and 8 at 2. The verifier generates each local image with actual points and the two-torsion class until reaching its full size. In particular $x=-2998$ gives the last required 2-adic generator; its ordinate exists by the unit-square criterion. The local square characters combine valuation parity with discrete logarithms of the unit part modulo $\mathfrak p$ at 3 and $\mathfrak p^{2e+1}$ at 2, where $e=v_{\mathfrak p}(2)$. Eight candidates survive at 3 and four at 2. Consequently the 2-Selmer group has order four and the Mordell–Weil rank is at most one. The 7-adic calculation below exhibits the nontorsion class $P$, giving rank exactly one. [Exact descent](descent.gp) · [Counts](descent.txt)

## One point in each 7-adic residue disk

The group $J(\mathbf F_7)$ has 38 elements. To compute the logarithm of $38P$ to first order, add $38P$ to the divisor $P+Q$ in Mumford coordinates using Cantor's algorithm. Its two support coordinates lift uniquely from the distinct simple residues of $0,-18$. They have $x$-displacements $7(4,4)\bmod49$ from these rational base points, and the two ordinates reduce to 81. With invariant differentials $dx/(2y)$ and $x\,dx/(2y)$ this yields
$$
 \log(38P)/7=(1,5)\pmod7.
$$
Indeed in each disk the coordinate divided by 7 is integral and only the constant term of each differential contributes to this first-order local integral. This also proves infinite order. A primitive invariant differential annihilating the rank-one rational Mordell–Weil group has reduction $(5+6x)\,dx/(2y)$ up to a nonzero constant. [Divisor arithmetic](common.gp) · [Local integral](chabauty.gp) · [Output](chabauty.txt)

There are seven residue disks. Their reductions are infinity and the six points with $x=0,2,3$ and $y=3,4$. At every finite point the displayed differential is a unit times a local parameter differential. At infinity its $x\,dx/(2y)$ coefficient is a unit in the parameter $x^2/y$. The abelian integral is injective on each such disk. Explicitly, the integral of a differential with integral coefficients and unit constant term between two parameters in $7\mathbf Z_7$ has leading term a unit times their difference. For higher terms, integration divides degree $k$ by $k$, and $k-1-v_7(k)>0$ for $k\ge2$. Thus the integral cannot vanish between two distinct points. Every rational point maps to a zero of this integral with base point infinity, so each disk holds at most one rational point. The five displayed rational points fill five different disks; any additional rational point must reduce to $x=2$ at 7.

## A sieve modulo 19

Good reduction at 5 gives $\#J(\mathbf F_5)=32$, which excludes rational 19-torsion. The rank is one, so $J(\mathbf Q)/19J(\mathbf Q)$ has order 19. The image of $P$ is nonzero: if $P=19G$, then $2P=38G$ reduces to zero at 7, while $(0,81)$ reduces to a finite point with nonzero ordinate and hence its divisor class is not two-torsion. Therefore every rational divisor class reduces to $nP$ modulo 19 for a single $n\in\mathbf Z/19$.

For $p=7,13$, write $M_p=\#J(\mathbf F_p)$, respectively 38 and 152. For every possible residue class $D=[(x,y)-\infty]$, compute the discrete logarithm of $(M_p/19)D$ relative to $(M_p/19)P$. Multiplication by $M_p/19$ kills all multiples of 19 and the projected $P$ has order 19 at both primes. At 7 the two unresolved points give $n=5,14$. At 13 the full list, including infinity, gives
$$ n\in\{0,1,2,4,8,11,15,17,18\}.$$
The sets are disjoint. This proves the rational-point list and the square-ratio obstruction. [Complete finite-group enumeration](sieve.gp) · [Discrete logarithms](sieve.txt)

## Reproduce

Run with PARI/GP 2.17.2 from this directory. All computations use exact arithmetic; the 7-adic roots are evaluated with eight digits, of which only the first two are needed.

    gp -fq identity.gp
    gp -fq -s 128M descent.gp
    gp -fq -s 128M chabauty.gp
    gp -fq -s 128M sieve.gp

[Independent complete rank, local-integral and Mordell–Weil sieve computations](../../r16-ap-ryley-formal-audit/README.md)
