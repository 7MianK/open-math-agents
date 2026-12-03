# The complete square-lift curve for the selected Ryley chord

For the specific chart in [arc.py](../r13-cubic-chords/arc.py), put $s=t^2$. In lowest projective terms the three cubic coordinates are
$$
X=A(s)/D(s),\qquad Y=sB(s)/D(s),\qquad Z=sC(s)/D(s).
$$
The four polynomials $A,B,C,D$ have respective degrees $510,511,511,510$. They are squarefree, pairwise coprime, nonvanishing at zero, and irreducible over the rationals. The final simultaneous square-root curve over the $t$-line has geometric genus **8161** and geometric gonality **8**. Its only automorphisms over the algebraic closure are the three independent square-root sign changes and $t\mapsto-t$.

## Verifying the square classes

With $n=1-65s^6$, represent a cubic-surface point in projective coordinates $(p_1,p_2,p_3;p_4)$. For a second representative $q$, set
$$
a=\sum_{i=1}^3 p_iq_i^2-np_4q_4^2,\qquad b=\sum_{i=1}^3 p_i^2q_i-np_4^2q_4.
$$
The chord intersection is the projective vector $ap-bq$. The verifier uses the Ryley point, exact rational chart parameters, and the same coordinate permutation as the original chart. It cancels the polynomial gcd of all four entries after each chord. The successive degree vectors are $(72,66,72,66)$, $(148,148,146,146)$, $(108,99,108,100)$, and $(510,512,512,510)$. At zero the middle numerators both vanish exactly once, with ratios of their linear coefficients to $D(0)$ equal to 1 and 4. Also $A(0)=D(0)\ne0$. After removing these known factors, reduction modulo 1009 preserves all four degrees, and all derivative gcds and pairwise gcds have degree zero. This proves squarefreeness and coprimality in characteristic zero. For irreducibility, intersect the possible degrees of a rational factor coming from the subset sums of the irreducible-factor degrees at good primes. Each intersection reduces to zero and the total degree already using primes up to 127. [Arithmetic verifier](certify.py) · [Irreducibility signatures](blocks.txt)

## Genus and the eight boundary points

Over the geometric $t$-line, the branch sets of the multiquadratic extension are the roots of $A(t^2),B(t^2),C(t^2),D(t^2)$. These are disjoint sets of $1020,1022,1022,1020$ simple points. The inertia labels are respectively $(100),(010),(001),(111)$ in the three square-root coordinates. There is no branch at zero or infinity. Each numerator block supplies a distinct parity coordinate, proving the geometric degree is eight. With 4084 branch points, Riemann–Hurwitz gives $2g-2=-16+4\cdot4084$.

For the seven quadratic subfields labelled $X,Y,Z,XY,XZ,YZ,XYZ$ the genera are respectively $1019,1020,1020,1020,1020,1021,2041$. Over the $s$-line the full cover has group $(\mathbf Z/2)^4$ by adjoining $\sqrt s$. The fifteen order-two character subfields are those of the eight square classes from $X,Y,Z$, with or without multiplication by $s$, omitting the trivial class. The subfield of $\sqrt s$ has genus zero. Every other one has genus at least 509 by the same branch count.

At $t=0$ the functions $X,Y/t^2,Z/t^2$ are respectively $1,1,4$. The smooth model has eight rational points over this value. At infinity, $Y$ and $Z$ have poles of order four and $X$ is finite. Their leading coefficients satisfy $Y_{\rm lead}^3+Z_{\rm lead}^3=-65$, so they cannot both be real squares. Thus there is no real lift at infinity. All remaining finite rational $t$ avoid every zero and pole by irreducibility. **Any additional rational point on the smooth model gives five strictly positive bases solving the original problem**, after clearing denominators. Such a point would have $|t|<65^{-1/12}$. Faltings implies there are finitely many rational points on this chart. The number outside the eight boundary points remains undetermined.

## Uniqueness of the gonal map and bounds on maps to other curves

Let $L$ be the geometric function field. For a second function $h$ of degree $m\le8$, consider $F=\overline{\mathbf Q}(t,h)$. This is an intermediate field of the elementary abelian degree-eight cover over $t$. If its degree $d$ over $\overline{\mathbf Q}(t)$ exceeds one, it contains a quadratic subfield of genus at least 1019. Yet by Castelnuovo–Severi the two functions generating $F$ give genus at most $(d-1)(md/8-1)\le49$. Hence $h$ factors through $t$. The minimum degree is eight and its maps differ only by a Möbius transformation.

For a map of degree $m$ to a curve of genus $j>0$, use the compositum of that function field with $\overline{\mathbf Q}(t)$. Write $d$ for its degree over $\overline{\mathbf Q}(t)$ and $e=md/8$ for its degree over the image curve. Now $d=2,4,8$. The intermediate genus is at least $1019$, $3057$, or $8161$ respectively. For $d=4$, the genus equals the sum of the genera of the three associated quadratic characters (by character decomposition of the space of differentials, or Riemann–Hurwitz). Castelnuovo–Severi gives $g(F)\le ej+(d-1)(e-1)$. It follows that **a nonconstant map to an elliptic curve has degree at least 1021**. A nonconstant map to a genus-two curve has degree at least 908. These bounds include non-Galois maps.

## The full geometric automorphism group

By uniqueness of the gonal map every automorphism descends to a Möbius transformation of the $t$-line. It normalizes the deck group and permutes branch sets according to their inertia labels. It therefore preserves the two unions of equal-size blocks, cut out by the homogeneous forms $U=A(t^2)D(t^2)$ and $V=B(t^2)C(t^2)$, of degrees 2040 and 2044, respectively.

Write $T_r$ for the usual unnormalized $r$-th transvectant of binary forms. The quadratic covariant
$$
T_4\big(T_{2040}(U,V),T_{2039}(U,V)\big)
$$
must be preserved up to scalar. By parity its only possible term is the product of the two homogeneous parameters. Modulo 4093 its coefficients are $(0,731,0)$, so it is nonzero in characteristic zero. Thus the pair $\{0,\infty\}$ is preserved. For a scaling $t\mapsto at$, the constant term and degree-two coefficient of $U$ are both nonzero, forcing $a^2=1$. For an inversion $t\mapsto a/t$, write $u_j$ for the coefficient of $t^j$ and $n=2040$. Coefficient comparison forces
$$
\left(\frac{u_{n-2}u_0}{u_nu_2}\right)^2=\frac{u_{n-4}u_0}{u_nu_4}.
$$
The denominators are units at 4093, and the residues are 1093 and 2664. Thus no inversion occurs, even over the algebraic closure. Both surviving base transformations lift, because each square class is represented by a rational function in $t^2$. The sign changes and $t\mapsto-t$ commute and give all sixteen automorphisms. Every positive-genus Galois quotient of this curve therefore has genus at least 509, by the character computation over the $s$-line. [Covariant verifier](automorphisms.py) · [Finite-field outputs](automorphisms.txt)

To reproduce, run **python certify.py**, **python blocks.py**, and **python automorphisms.py** with python-flint 0.9 and SymPy. The expanded high-degree polynomials are not needed as data.

## An all-height obstruction for a direct tangent

A one-step tangent construction from the signed point has a stronger local constraint than the multi-chord construction above. Normalize the right-hand base to 1. The signed rational point is $P=(1,-a^2,-b^2)$ on the affine cubic with right-hand side $1-a^6-b^6$. If a second point $R=(u^2,v^2,w^2)$ lies in its tangent plane, then
$$
1=a^6+b^6+u^6+v^6+w^6,\qquad
u^2=1-L,\qquad L=a^6+b^6+a^4v^2+b^4w^2.
$$
For $G(v,a)=(v^2+a^2)^2(v^2-2a^2)=v^6-3a^4v^2-2a^6$, eliminating $u$ gives
$$
G(v,a)+G(w,b)=-3L^2+L^3.
$$
Over $\mathbf Q_3$ the first equation forces the five bases to be integral, with exactly one unit. Indeed, a common power of 3 clearing a pole would require one to five unit sixth powers, each 1 modulo 9, to sum to zero modulo 9. Integral input then forces exactly one unit by the same count.

If both $a,b$ are nonunits, the tangent plane forces $u$ to be the unique unit. Set $k=\min v_3(a,b,v,w)>0$ unless all four vanish. Now $v_3(L)\ge6k$. Divide the last equation by $3^{6k}$. Its right-hand side is 0 modulo 9. On the left, a primitive integral pair gives one of $1,5,7$ for $G$ modulo 9. A nonprimitive pair gives zero. At least one of the normalized pairs is primitive, and no two residues in $\{0,1,5,7\}$ sum to 0 modulo 9 except $0+0$. This is a contradiction. Therefore a non-boundary direct tangent square lift requires exactly one of $a,b$ to be a 3-adic unit. In particular, **all direct tangent directions and all nonzero rational parameters $a=t^2,b=2t^2$ are excluded** at 3.

The same identity excludes a nonconstant rational formal tangent arc at the split point $(u,a,b,v,w)=(1,0,0,0,0)$. In $\mathbf Q[[t]]$, take $k$ to be the smallest order of the four vanishing functions. The coefficient of $t^{6k}$ gives two binary sextics $G$ adding to zero, with at least one input nonzero. A common 3-adic scaling makes at least one of the four rational coefficients a unit. The same congruence prohibits their sum vanishing.

The unit requirement is sharp as a local condition on the two selected bases. In unnormalized coordinates take $a=1$, $b=w=3$, $u=v=0$ and choose $f\in\mathbf Q_3$ with $f^6=1+2\cdot3^6$, which exists by strong Hensel at $f=1$. Allowing $u,v$ to vary near zero leaves the two equations solvable for $f,w$. Their Jacobian at this point has diagonal $6f^5,-4b^5$ and zero lower-left entry, which gives a 3-adic neighbourhood with all coordinates nonzero. [Finite congruence and exact identity checks](tangent_obstruction.py)

An alternative split point supports genuinely positive local square lifts. Its trigonal quotient has genus exactly six for every positive rational coefficient specialization in the stated region. [Full genus proof](tangent-family.md)
