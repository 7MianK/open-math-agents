# Binary-quadratic parameterizations of the sum of five sixth powers

We consider homogeneous rational quadratic forms with $\sum_{i=1}^5 Q_i(T,U)^6=F(T,U)^6$, where $F$ is positive definite and the ratio map is nonconstant. The argument allows each $Q_i$ to contain a multiple of $F$.

## Necessary splitting of the roots of the denominator

Let $K$ be the imaginary quadratic splitting field of $F$, and let $\alpha$ be a root. Then $\sum Q_i(\alpha,1)^6=0$. If $p=7$ splits or ramifies in $K$, the local residue field is $\mathbf F_7$. After dividing by the minimum valuation, the number of unit terms is between one and five and is their sixth-power sum modulo the uniformizer. This cannot vanish. Thus all $Q_i(\alpha,1)$ would be zero, forcing every $Q_i$ to be proportional to $F$. Therefore 7 is inert.

Likewise, if 3 splits or ramifies, the residue field is $\mathbf F_3$ and the ramification index $e$ is one or two. Each unit $v$ satisfies $v^2=1+\pi A$ and $v^6\equiv1\bmod\pi^{e+1}$. Nonunits contribute zero at that precision. The number of unit terms is one to five. The only multiple of three in that range is 3, with valuation exactly $e$, still incompatible with a vanishing sum. Thus 3 is inert. At a split 2, odd sixth powers are 1 modulo 8 and the same contradiction excludes splitting.

## Four real directions are necessary even with nonzero constant components

After an invertible real binary change of variables, the functions $Q_i/F$ on the real projective line are $c_i+r_i\cos(\theta-\phi_i)$, with $c_i\in\mathbf R$ and $r_i>0$ on each nonconstant coordinate. The angle $\theta$ goes once around the double-angle circle of projective directions. For harmonics $2,4,6$, expansion of the sixth power gives a strictly positive coefficient times $\exp(-2ki\phi_i)$, for $k=1,2,3$ respectively. Positivity follows by collecting positive even powers of $c_i$ and noting the nonzero contribution from $\cos^6$. Let $z_j=\exp(-2i\phi_j)$ run over distinct harmonic directions. For all $k=1,2,3$ there must be a zero linear combination of the $z_j^k$ with every coefficient strictly positive.

One direction cannot give zero. For two directions cancellation for $k=1$ forces antipodal points, whose squares coincide. For three distinct directions write their positively oriented circular gaps $g_1,g_2,g_3$ with circumference one. For $k=1$ the origin is strictly inside the triangle, so every gap is in $(0,1/2)$. Its three squared vertices are distinct because an antipodal pair is incompatible with a positive dependence on three distinct vertices. For the squared triangle the signs of $\sin(4\pi g_j)$ must all agree by the signed determinant formula for a positive dependence. Thus either all gaps are below $1/4$ or all are above. Their sum forces the second case. For the cubed triangle the signs of $\sin(6\pi g_j)$ distinguish gaps below $1/3$ from those above. The sum excludes all strictly on either side. If a determinant vanishes, the positive relation forces all three to vanish. The only multiple of $1/6$ strictly between $1/4$ and $1/2$ is $1/3$, giving coincident cubed vertices. This contradiction proves that at least four distinct nonconstant harmonic directions modulo $\pi$ are required. Constant components $c_i$ and constant coordinates are unrestricted.

## Exact 7-adic models for the four exceptional reductions

For $F=T^2+U^2$, $X=T^2-U^2$, $Y=2TU$ one has $X^2+Y^2=F^2$. Each of the four nontrivial four-term projective reductions in the [contact calculation](../r10-conics/contact.py) is realized by an exact local conic over $\mathbf Q_7$. The constants $\sqrt2$ and $c=\sqrt{-1/10}$ both exist in $\mathbf Q_7$ by reduction and Hensel's lemma.

For the two centered reductions use

$$
 (B_1,B_2,B_3,B_4)=\left(X,Y,\frac{X+Y}{\sqrt2},\frac{X-Y}{\sqrt2}\right),
 \qquad\sum B_i^6=\tfrac54 F^6.
$$

The second reduction follows by replacing $(X,Y)$ by $(X+2Y,Y-2X)$, for which the sum of their squares is $5F^2$. For the other two reductions take

$$
  (B_1,B_2,B_3,B_4)=(cF+X,cF-X,cF+Y,cF-Y),
  \qquad\sum B_i^6=-\tfrac{88}{125}F^6 .
$$

Use $(X,Y)$ or $((X+Y)/\sqrt2,(X-Y)/\sqrt2)$ respectively. For any of these identities write the constant on the right as $\lambda$. Taking $Q_i=7B_i$ for four coordinates and $Q_5=(1-7^6\lambda)^{1/6}F$ gives a nonconstant local sextic identity. The sixth root exists near 1 in $\mathbf Q_7$. These mixed models have just two real harmonic directions and $c^2<0$, consistent with the real obstruction. No rational solution follows. [Exact polynomial checks and the four reduced shapes](checked-models.txt)

Run from this directory with Python 3 and SymPy.

    python verify_models.py
