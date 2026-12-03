# Two obstructions for the balanced sextic

All 28 constructed residuals \(N=((A+B)^6-A^6-B^6)/42^6\) are excluded at every rational height when the three remaining positive bases satisfy \(x+y=z\). The shortest proof uses one elliptic quotient: a prime \(p\nmid66\) at which \(v_p(N)\) is odd would give two independent rational Kummer classes, but all 28 quotients have certified rank one. The standalone GP verifier recalculates each residual, proves the prime witness, certifies the cubic class and unit groups and computes the rank. [Rank criterion](rank-criterion.md) · [Standalone verifier](rank-28.gp) · [28 results](rank-28.txt)

A second calculation uses both elliptic quotients. Nineteen of the 28 exclusions follow immediately from local images of the global 2-Selmer groups. The three-point identity below eliminates eight others. The last uses that identity and the exact rank one of the direct quotient. [Input generation](../../r10-balanced-sums/search.py) · [28 exact outcomes](audit.json)

## Three points on a rational line

The balanced equation and direct elliptic quotient are
\[
 Kz^6=c^6+15c^4h^2+15c^2h^4+33h^6,\qquad
 E:\ Y^2=X^3+15KX^2+15K^2X+33K^3,\qquad K=32N .
\]
The affine quotient map is \(X=Kc^2/h^2,\ Y=K^2z^3/h^3\). Put \(x_1=h+c,\ x_2=h-c,\ x_3=-2h\). Changing the distinguished base gives three source points
\[
 (c_i:h_i:z_i)=(x_j-x_k:-x_i:2z)
\]
for cyclic permutations \((i,j,k)\). Their elliptic images have
\[
 X_i=K(x_j-x_k)^2/x_i^2,\qquad Y_i=-8K^2z^3/x_i^3 .
\]
Write \(e_2=\sum_{i<j}x_ix_j,\ e_3=x_1x_2x_3\). From \(\sum x_i=0\) follow \((x_j-x_k)^2=-3x_i^2-4e_2\) and \(e_3/x_i^3=1+e_2/x_i^2\). Thus all three images lie on the line \(Y=(2Kz^3/e_3)(X-K)\). Their sum is the identity of \(E\), so their global Kummer labels sum to zero over \(\mathbf F_2\).

For every input the verifier checks a prime \(p\nmid66\) at which \(v_p(N)\) is nonzero modulo six. If a signed base were zero, then \(64Nz^6=2t^6\). Two equal signed bases would give \(64Nz^6=66t^6\). The valuation rules out both cases. Distinct \(x_i\) give distinct \(X_i\) here since \(e_2=-\sum x_i^2/2\ne0\) and opposite \(x_i\) would force the third to be zero.

## Global labels

Both elliptic quotients use the cubic field of discriminant \(-1188\). At good odd primes the calculation specializes the 2-coverings and checks the finite elliptic groups. At odd primes dividing the residual it uses the squareclass of \(X-K\rho\) for simple local roots \(\rho\) of the untwisted cubic. The verifier checks the exact square polynomial representing each Kummer label in the cubic algebra. The same allowed pairs of labels apply to all three cyclic normalizations. [Generation](scan.py) · [Good and ramified prime methods](../README.md)

Nine rows survive the finite tests alone. In eight, no three allowed direct labels sum to zero, even allowing repeats. For \(A=49294931,\ B=112580928\), the five remaining pairs have direct labels \(2,3,4,5,7\). Each image would therefore represent a nonzero element of \(E(\mathbf Q)/2E(\mathbf Q)\). PARI returns \([1,1,2,[]]\) for the rank and trivial rational torsion. The quotient has just one nonzero element, so three such elements cannot sum to zero.

For the planted case \(N=2^6+3^6+5^6=16418\), the rational source point is \(c=-1,\ h=5,\ z=1\). Finite-group calculations recover the three actual direct labels \(4,3,7\); their sum over \(\mathbf F_2\) vanishes. [Verification output and control](audit.json)

Run from this directory with PARI/GP 2.17.2, Python and SymPy.

~~~sh
python scan.py
python verify_balanced.py --recompute
gp -fq -s 192M rank-28.gp
~~~
