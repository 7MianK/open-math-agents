# One isomorphism class of ternary cubic coverings on AP row 45

Put $N=16829761372931924273$, let $K=\mathbf Q(\theta)$ with $f(\theta)=\theta^3+30\theta^2+60\theta+12=0$, and take the totally positive element

$$\gamma=11551489899071508\theta^2+343943789306256911\theta+615647778528778658,\qquad \operatorname{Norm}(\gamma)=4N.$$

All six surviving sixth-power classes in the AP descent give isomorphic coverings over $\mathbf Q$. In particular a genuine progression on this row would give a rational point on a **single** plane cubic $T_\gamma$. The curve has points everywhere locally. Its rational solubility remains unresolved.

## Identification of the classes

In terms of the certified fundamental units $u_1,u_2$, the six representatives are $-a u_1^i u_2^j$ with the same element $a$ and exponent pairs

$$(1,3),(1,5),(3,1),(3,3),(5,1),(5,5).$$

Take $\gamma$ to be the first. The ratio of any two representatives is a square $U^2$ of a unit. The following explicit identities hold in $K$:

$$u_1=12(\theta^2/12+5\theta/2+5)^3,\qquad
u_2=3(-\theta^2/6-5\theta-9)^3.$$

Thus $U=s\kappa^3$ for $s\in\mathbf Q^*$ and $\kappa\in K^*$. In particular $\gamma'/\gamma=s^2\kappa^6$. Since both have norm $4N$, $s^2\operatorname{Norm}(\kappa)^2=1$. On the genus-109 covering with equation $\gamma t^2\beta^6=(2d^2-\theta z^2)\operatorname{Norm}(\beta)^2$, the map $[\beta]\mapsto[\beta/\kappa]$ identifies the two twists. This also identifies their local points, so the explicit adelic point on the first covering applies to the other five.

## The ternary cubic

For a polynomial in $\theta$ of degree at most two, its quadratic coefficient is $\operatorname{Tr}_{K/\mathbf Q}(a/f'(\theta))$, by Lagrange interpolation. Every rational point on the genus-109 covering with $t\ne0$ therefore gives $[\eta]=[\beta^2]\in\mathbf P(K)$ satisfying

$$T_\gamma:\quad\operatorname{Tr}_{K/\mathbf Q}(\gamma\eta^3/f'(\theta))=0.$$

The same construction applied after local lifting gives a point at each completion. The isomorphism between ternary cubics replaces $\eta$ by $\eta/\kappa^2$. Geometrically the trace equation is a diagonal sum of three cubes with nonzero coefficients. Over $\mathbf Q$, write $\gamma\eta^3=M-\theta B$. The map to the prior plane cubic $\operatorname{Norm}(M-\theta B)=4NV^3$ takes $V=\operatorname{Norm}(\eta)$. Its generic degree is three: over an algebraic closure there are $3^2$ projective choices of componentwise cube roots and the prescribed value of $V$ cuts them down by three. The Jacobian of $T_\gamma$ is the Mordell curve $y^2=x^3-3391N^2$, as verified by computing and comparing the minimal Weierstrass models.

The coordinates $(X,Y,Z)$ used below are coefficients in the following integral basis of $K$:

$$-(147\theta^2+4128\theta+922)/2,\qquad
-(161\theta^2+4522\theta+1010)/2,\qquad
-(307\theta^2+8632\theta+1928)/2.$$

The primitive form is
$$
-941151X^3+1160346X^2Y-2609588X^2Z-3936841XY^2+
3527996XYZ-35282535XZ^2+806374Y^3-7244294Y^2Z+
1210643YZ^2+93380822Z^3.
$$

## Complete height exclusion

At the two primes dividing $N$, the form depends on two linear coordinates. The common kernel of its polar quadrics is the vertex. On the resulting binary form in the quotient there is exactly one rational projective root, so **every** rational point, including the vertex, must lie on the following line at that prime:

$$693941752X+Y+563182409Z=0\pmod {740945129},$$
$$18592028086X+Y+7899949300Z=0\pmod {22713910537}.$$

An integral basis matrix $B$ of the resulting lattice is stored in `lattices.json`; it has determinant of absolute value $N$. In integral coordinates $(x,y,z)$ with $(X,Y,Z)^t=B(x,y,z)^t$, exact enumeration finds no primitive point with $\max(|x|,|y|,|z|)\le32000$. The operator norm for the maximum norm is
$$\|B^{-1}\|_\infty=12013862453587/16829761372931924273.$$
Consequently **no rational point has primitive integral coordinates with**
$$\max(|X|,|Y|,|Z|)\le44\,827\,578\,642$$
in the stated basis. Projective primitiveness in the original integral basis implies primitiveness in the lattice basis.

For each pair $(x,y)$ in the signed projective box, the verifier enumerates the possible values of $z$ modulo 251 and 257, handling $y=0$ and the case where both coordinates vanish modulo a sieve prime. As $251\cdot257>2\cdot32000$, each matched residue gives at most one integer $z$ in the box. Further primes and exact integer evaluation check the surviving points. The altered cubic in `planted-input.txt` has the prescribed primitive point $(-9,11,1)$, recovered by the same program. This is a height result about the specific 3-cover and does not prove that its rational points are empty.

~~~sh
gp -fq < verify.gp
gp -fq < model.gp > model.txt
GP=gp python lattices.py
g++ -O3 -std=c++17 scan.cc -o /tmp/ternary-cover-scan
/tmp/ternary-cover-scan 32000 < input.txt
/tmp/ternary-cover-scan 32 < planted-input.txt
~~~

## Rational lines with unbounded point coordinates

In the lattice coordinates $(x,y,z)$, the curve has no rational point on any line $a x+b y+c z=0$ with primitive integer coefficients of maximum absolute value at most 240. There is no bound on the rational-point coordinates in this result. The verifier enumerates all projectively normalized line coefficients in the box. For each prime through 131 it computes the rational points of the reduced cubic and marks all rational lines meeting them, including the infinity charts. Any line through a rational point must pass every resulting test. For the other 782 possible lines, the program substitutes a homogeneous basis of that line, factors the resulting binary cubic exactly over the rationals, and checks the point omitted by the affine parameter. None of those cubics has a rational projective root. The planted test retains seven rational lines of height at most seven, and reconstructs the prescribed point from their restrictions.

~~~sh
g++ -O3 -std=c++17 line_scan.cc -o /tmp/ternary-line-scan
/tmp/ternary-line-scan 240 < input.txt > lines-240.txt
python lines_check.py input.txt lines-240.txt
/tmp/ternary-line-scan 7 < planted-input.txt > planted-lines.txt
python lines_check.py planted-input.txt planted-lines.txt
~~~
