# Eight rational linear forms have a squarefree sum of sixth powers

Let L₁,…,Lₘ be rational binary linear forms whose span has dimension two. If m≤8, the binary form P=ΣLⱼ⁶ has six distinct zeros over the algebraic closure. The projective curve Z⁶=P(X,Y) is therefore smooth of genus ten.

No real projective point is a zero: all terms are nonnegative, and independent linear forms have no common projective zero. A repeated zero would have degree at most three over Q, since its entire Galois orbit is repeated. A real linear or cubic factor would give a real zero; it remains to rule out a nonreal quadratic one. Work over a quadratic completion at 3, or over Q₃ itself when this quadratic splits. Let zⱼ be the value of Lⱼ at one representative of the zero. Some zⱼ is nonzero, and Σzⱼ⁶=0. Divide by the common smallest power of a uniformizer to make every zⱼ integral with at least one unit.

In the split case every unit sixth power is 1 modulo 9 and every nonunit sixth power is zero. Thus the number of units is at least nine. In a ramified quadratic extension, let π be a uniformizer. The residue field is F₃ and v(3)=2. Write a unit as ±(1+πw). Expanding the sixth power gives 1 modulo π³, while a nonunit gives zero. A rational integer divisible by π³ is divisible by 9. Hence at least nine zⱼ are units here as well.

The unramified quadratic field is K=Q₃(i). Let α be the nonrational affine coordinate of the putative double root. Before common scaling write zⱼ=aⱼ+bⱼα for rational aⱼ,bⱼ. Since the root is repeated, Σbⱼ zⱼ⁵=0. Combining with Σzⱼ⁶=0 also gives Σaⱼ zⱼ⁵=0. In particular,

    Σ conjugate(zⱼ) zⱼ⁵ = 0.

Common multiplication of all zⱼ by any K-scalar preserves this identity. The common valuation normalization therefore remains valid. For z=a+bi integral in K, its rational part is

    Re(conjugate(z) z⁵) = a⁶+b⁶−5a²b²(a²+b²).

If neither a nor b is a unit the expression is zero modulo 9. If precisely one is a unit it is one modulo 9. If both are units, write a²=1+3u and b²=1+3v for u,v in Z₃. Their product times their sum is 2 modulo 9, so the displayed value is 2−10≡1. Taking real parts in the identity shows that the number of unit zⱼ is a multiple of nine. Since 1≤m≤8 this contradiction proves squarefreeness.

For the plane equation the partial derivative in Z is 6Z⁵, so a singularity would require a repeated branch root at Z=0. A smooth plane sextic has genus (6−1)(6−2)/2=10. The lemma also applies to every quintet without any reflection symmetry. Eighteen forms give a positive-coefficient counterexample to an unrestricted statement:

    8(X⁶+Y⁶)+(X+Y)⁶+(X−Y)⁶ = 10(X²+Y²)³.

Here the eight copies of X and eight copies of Y are counted separately. The ranges nine through seventeen are undecided by this argument. [Exact local controls](general.py)

## Sharpness for quarter-turn pairs and a five-term real control

For the Q(i) repeated root, suppose the linear forms come in quarter-turn pairs: each value z is accompanied by iz, up to sign. Their 3-adic unit count is even. The unramified calculation requires it to be a positive multiple of nine, so at least eighteen terms are necessary in this subclass. The eighteen-form identity above attains the bound.

Allowing positive real algebraic lengths gives five distinct forms with an actual double, rather than triple, complex branch root:

    234X⁶ + (41/4)((X+Y)⁶+(X−Y)⁶) + (2X+Y)⁶ + (2X−Y)⁶
       = (45/2)(X²+Y²)²(17X²+Y²).

To view the left side as five unweighted sixth powers, scale the first form by the positive sixth root of 234 and the next two by the positive sixth root of 41/4. The repeated quadratic factor and the remaining simple factor are distinct. Both reflected pairs have positive center and width.
