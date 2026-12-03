# Turning a balanced sixth-power identity into five powers against one

The public numerical tables give seven summands for a sixth power. Lander, Parkin and Selfridge's example has right-hand base 1141. Wannes de Smedt's recent table entry has right-hand base 59819. The numerical verifier checks both identities from their actual coordinates. The searches located no public positive example using either six or five summands. [Original survey](https://doi.org/10.1090/S0025-5718-1967-0222008-0) · [Current verified seven-term results](https://powersums.jorisperrenet.com/6th-powers/6-1-7-coprime-7/) · [Sixth-power status](https://mathworld.wolfram.com/DiophantineEquation6thPowers.html)

## Which balanced identities can transfer?

Suppose the six coordinates of a balanced three-against-three complex identity, after common scaling, are nonzero rational bases times twelfth roots of unity. Their sixth powers are signed rational sixth powers. For transfer to five-against-one, permute coordinates and sides to place the exceptional sixth power on the right with positive sixth sign. The three left phases are then even powers of $\zeta_{12}$ and the other two right phases are odd powers. A common twelfth root gives the normalization $F>0$ real. Put $L=\mathbf Q(\zeta_6)$, $L'=\zeta_{12} L$. The left coordinates and $F$ lie in $L$, while the other two right coordinates lie in $L'$. The splitting $\mathbf Q(\zeta_{12})=L\oplus L'$ controls both quadratic and linear side conditions.

- **Gaussian phases.** With just real or imaginary phases, any additional equal-square identity gives $F^2=\sum_{i=1}^5 a_i^2$. Cubing the right side strictly exceeds the desired sum of sixth powers.
- **The Bremner–Kuwata surface.** Pair left and right coordinates, write $D_i=X_i^2-Y_i^2$ and $P_i=X_iY_i$. Kuwata's equation (1.3) becomes $D_i+D_{i+1}+P_{i+1}-P_i=0$ cyclically. Every $D_i$ lies in $L$. Two $P_i$ lie in $L'$ and one in $L$. The equations force all three $L'$ components to agree, forcing a zero coordinate. This covers the entire surface at arbitrary parameter height. The verifier checks signs against Kuwata's numerical point. [Kuwata, §1, equations (1.1)–(1.3)](https://doi.org/10.1216/rmjm/1181068763)
- **Simultaneous degrees 1, 2 and 6.** The linear equation forces the two coordinates in $L'$ to cancel, and the three left coordinates to sum to $F$. The left coordinates occupy rational lines $1,\omega,\omega^2$, where $\omega^3=1$ and $\omega\ne1$. Three on the real line give the Gaussian case because the right pair has real square. One nonreal term cannot give real sum. Two nonreal terms on one line cancel each other, leaving a single term equal to $F$. With three nonreal terms, both nonreal lines must occur, their signed coefficient sums are equal, and the unique term on the singleton line has magnitude $F$. A summand of magnitude $F$ is impossible with four other positive summands. The outstanding pattern is $(A,u\omega,u\omega^2)$ with $F=A-u$. The quadratic equation forces the square of either cancelling coordinate to be $uF$. This is real, and the coordinate in $L'$ must be purely imaginary. Writing $z=-u/F$, the sixth-power identity reduces to $3z(z^2-z+1)(z^3-z^2+3z-2)=0$, which has no nonzero rational root. [Choudhry, discussion of simultaneous degrees 1, 2 and 6](https://indianmathsoc.org/ms/mathstudent2012.pdf#page=66)

For all simultaneous degree-2 and degree-6 identities, grouping the signed squared coordinates by the three cube roots of unity gives $F^2=S_0-S_2$ and $S_1=S_2$, where $S_j$ is a sum of base squares. Both nonreal groups must be nonempty by strict convexity. The real group must have at least two terms since $F$ exceeds every single base. Thus the group sizes are $(3,1,1)$, giving two repeated bases, or $(2,2,1)$ up to conjugation, giving
$$
D^2+E^2=C^2,\qquad A^2+B^2=F^2+C^2.
$$
These equations define the second branch, with the objective $A^6+B^6+C^6+D^6+E^6=F^6$. No linear relation between $F$ and positive summands has been assumed.

## An elliptic curve and an infinite-order section

Normalize $C=1$, take $d=D/C,\ e=E/C$, and write $K=1-d^2e^2$. For positive rational Pythagorean legs $3/4<K<1$. The squared quantities of interest are $\alpha=A^2/C^2,\ \beta=B^2/C^2,\ \gamma=F^2/C^2$. Let $a=\alpha-1,\ b=\beta-1$. Both are positive since $F>A,B$ and $\gamma=\alpha+\beta-1$. The original sixth-power equation reduces exactly to
$$
ab(a+b+2)=K.
$$
The elliptic coordinates $X=-4ab,\ Y=4ab(a-b)$ satisfy
$$
E_K:\quad Y^2=X^3+(2X+4K)^2.
$$
For $X\ne0$ the inverse gives
$$
\alpha=-\frac{4K+Y}{2X},\qquad
\beta=-\frac{4K-Y}{2X},\qquad
\gamma=-\frac{4K+X}{X}.
$$
Consequently any rational point with $\alpha,\beta>1$ and all three quantities rational squares gives five positive rational bases and the positive sixth-power target. Clearing denominators then gives the integral equation.

Every such triangle supplies $T=(0,4K)$ of order three and
$$
Q=(-4d^2e^2,\,4(e^6-d^6))
$$
of infinite order. Indeed the line $Y=2X+4K$ meets $E_K$ triply at $T$. The point $Q$ comes from $a=e^4/d^2,\ b=d^4/e^2$. In a primitive integral Pythagorean triple the hypotenuse is a 3-adic unit and exactly one leg is a multiple of 3. Hence $K\equiv1\bmod3$, the cubic discriminant $-256K^3(27K-8)$ is a unit at 3, and $Q$ reduces to $T$ or $-T$. Its nonzero abscissa distinguishes it from either over the rationals. The kernel of good reduction of an elliptic curve over $\mathbf Q_3$ is torsion-free by the formal logarithm on $3\mathbf Z_3$. Thus $Q$ has infinite order. The three values from $Q$ itself are $K/d^2,K/e^2,(d^4+e^4)/(d^2e^2)$ up to interchanging the first two. The last value cannot be a rational square, by Fermat's theorem that the sum of two nonzero fourth powers cannot be a square.

The full three-square recovery curve has genus 19. Adjoin the square roots of $\alpha,\beta,\gamma$ to the function field of $E_K$. Each has two simple zeros exclusive to that function. For $\alpha$ and $\beta$, these lie over $X^2+4X+16K=0$ with respective ordinates $-4K,+4K$. For $\gamma$ the zeros lie over $X=-4K$. The three distinct pole locations are $O,T,-T$. The pole pairs for the individual functions are $(O,T),(O,-T),(T,-T)$. The independent zeros imply geometric degree eight, and all nine branch points have ramification index two. Riemann–Hurwitz gives $2g-2=9\cdot4$.

For any prescribed finite set of primes there are infinitely many rational points on $E_K$ giving positive $\alpha,\beta,\gamma$ which are squares at every prescribed prime. Near $T$, $X$ is a uniformizer, $\beta\to1$, $\gamma/\alpha\to1$ and $\alpha X\to-4K$. Choose a common positive multiple $R=mQ$ in a sufficiently deep formal group at all prescribed places. In a local parameter, $X(T+nR)$ is a convergent power series in $n\log R$ whose linear coefficient is nonzero; deeper in the disk its quotient by the linear term is a local square. For each prime one can hence choose integer $n$ in a nonempty open residue class making $-4K/X(T+nR)$ a square: choose the valuation parity and unit square class of $n$ separately. Exact Hensel unit criteria at 2 can be obtained by taking the disk small enough for a ratio of units to be 1 modulo 8. Combine the conditions by CRT. The real elliptic curve is connected because the cubic discriminant is negative. Multiples of an infinite-order real point in any arithmetic progression are dense in that circle. On the real side just below $X=0$ at $T$, $a>0$ and $b=-X/(4a)>0$. These give the strict positivity throughout an open arc. This finite-place statement allows the rational point to vary with the set of primes.

## Computations and controls

For the primitive $(3,4,5)$ triangle, PARI gives rank exactly 2. With $P=(-416/625,25948/15625)$, the point $T+2982P$ gives three positive rational values, respectively between $1.038$ and $1.039$, $4.563$ and $4.564$, and $4.601$ and $4.602$. Each is square over $\mathbf Q_2,\mathbf Q_3,\mathbf Q_7$, and all three fail at 5. The small example $P$ gives $(89/25,213/200,29/8)$.

For each of the 39 primitive triangles with hypotenuse at most 250, we exhaustively tested the smaller of $A/C,B/C$ through reduced denominator 15,000. In every positive completion the smaller ratio $r$ exceeds 1 and is less than $4/3$, since $K\ge 2r^2(r^2-1)^2$ and $K<1$. For fixed $r$, the discriminant for the other squared coordinate is $(r^2+1)^2+4K/(r^2-1)$. Good-prime residue filters allow the pole and $r=\pm1$ charts conservatively at every prime, and impose the two rational square conditions away from these charts. All 39 searches ruled out every candidate in this range. For the planted relaxation $K=12966940800/13841287201$, the same filters and exact reconstruction give $A/C=B/C=61/49$ and $F/C=71/49$. This control uses its stated $K$ without imposing that it come from rational Pythagorean legs.

Reproduce with **python3 verification.py**, **gp -fq explicit.gp**, **python3 scan.py 250**, then **g++ -O3 -std=c++17 recover.cpp -o recover.app** and **python3 recover.py 15000**. Rank and recovered-point outputs are in the adjacent text and JSONL files.
