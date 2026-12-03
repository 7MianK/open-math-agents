# Two coordinate points on the sixth-power fourfold

Let `X` be the projective fourfold over the rationals defined by

```
A₁⁶ + A₂⁶ + A₃⁶ + A₄⁶ + A₅⁶ = F⁶.
```

A coordinate point has one nonzero `Aᵢ`, equal to `F` or `−F`. A morphism from `P¹` of degree `d` is represented by six homogeneous binary forms of degree `d` without a common geometric zero. Here degree means the degree of the pullback of the hyperplane bundle, including the degree of any covering of the image.

**Theorem.** If a rationally defined morphism passes through two distinct coordinate points at rational parameter values, its degree is even and at least 14. The paper argument gives a lower bound of 10. Exhaustive finite-field calculations cover the remaining degrees through 12. Both the case of different coordinate indices and the case of opposite signs on the same coordinate are included. For a geometrically rational image with a rational normalization `P¹`, a smooth rational marked point automatically has a rational preimage. The argument requires rational parameter values for both marks and leaves open the original question of a five-to-one identity.

## Contact over the rationals

At a real parameter with `F=εAᵢ≠0`, put `m=min(ord Aⱼ)` over the nonzero remaining coordinates. For a nonconstant morphism that minimum exists. Positivity of the leading sixth powers gives `ord(F⁶−Aᵢ⁶)=6m`, and the other five factors of `F⁶−Aᵢ⁶` are units at the point. Thus `ord(F−εAᵢ)=6m`. In degree six the proposed constraint `F−εAᵢ=cL⁶`, with `L` vanishing at that parameter, is compulsory. Also `F` never vanishes on the real projective line since that would give a common real zero. An odd-degree real binary form has a real projective zero, so the degree is even. If a proposed two-point construction additionally requires the homogeneous identity `F−εAᵢ=c T⁶` for a nonzero binary form `T`, its degree is `6 deg T`. In that construction the first degree still open after the theorem is 18.

## Reduction over the field of seven elements

We prove a stronger finite-field lemma. If forms `F,A₁,…,A₅` of equal degree `d≤8` in `k[S,T]`, `k=F₇`, satisfy the equation of `X` and are not all zero, exactly one `Aᵢ` is nonzero, and `F=ζAᵢ` for some `ζ∈k*`.

First remove their common polynomial factor and write `d` for the resulting degree. At each of the eight points of `P¹(k)` some form is nonzero. A nonzero sixth power in `k` is one, so exactly one of the five `Aᵢ` is nonzero there and `F` is nonzero. The supports `Sᵢ` of their values partition the eight points. These statements use at most five summands. In addition, a sum of at most five sixth powers of binary forms can vanish identically over `k` only when the forms all vanish. Otherwise divide by their gcd and evaluate at a rational point, obtaining between one and five copies of one. In particular if `F=ζAᵢ` identically, the lemma follows. We now assume that no such identity holds.

For `a∈Sᵢ`, let `ζₐ=F(a)/Aᵢ(a)` and let `Lₐ` be a linear form vanishing at `a`. The other four `Aⱼ` vanish at `a`. Factoring the identity `F⁶−Aᵢ⁶=Σⱼ≠ᵢ Aⱼ⁶` shows that `Lₐ⁶` divides `F−ζₐAᵢ`, since the five other factors do not vanish there. The factors are `F−ζAᵢ` for the six distinct `ζ∈k*`. Thus `d≥6`, and with `e=d−6≤2` we have

```
F − ζₐ Aᵢ = Lₐ⁶ Qₐ,     deg Qₐ=e.
```

Within each support the `ζₐ` are distinct. A repeat at two points would give two distinct sixth-power linear factors of the same nonzero form of degree at most eight. Hence each support has size at most six. For evaluations fix representatives `(t,1)` and `(1,0)` for `P¹(k)`. At `b≠a`, `Lₐ(b)⁶=1`, so `Qₐ(b)=F(b)−ζₐAᵢ(b)`.

If the complement of `Sᵢ` contains at least `e+1` points, the values `F(b)` there determine `Qₐ` uniquely, independently of `a∈Sᵢ`. Three members `a,b,c` of the support would then give `(ζₐ−ζ_b)Aᵢ(c)=0`, which is impossible. Such a support has size at most two. If every support has this property, write `Qᵢ` for its common form. Any pair `Qᵢ,Qⱼ` agrees outside `Sᵢ∪Sⱼ`, at four or more points, hence agrees identically. Their common form `Q` takes the value `F` everywhere, by choosing a support omitting each point. A two-element support `{a,b}` would imply `F(b)=Q(b)=F(b)−ζₐAᵢ(b)`. Thus every support has one member. Five supports cannot cover eight points.

The only remaining possibility is `e=2` with a six-element support `Sᵢ`. Let `J` be the product of the linear forms of the two complementary points. Each pair `Qₐ,Q_b` agrees at the complementary points, so `Qₐ−Q_b=kₐᵦJ` for a scalar. At `c∈Sᵢ` different from both `a,b`, we get

```
(ζ_b−ζₐ) Aᵢ(c) = kₐᵦ J(c).
```

Consequently `Aᵢ(c)/J(c)` is constant on each four-element subset left after deleting a pair. Any two such subsets intersect, so there is one nonzero scalar `h` working on all six points. On the other two points both `Aᵢ` and `J` vanish. For `a∈Sᵢ`, the quadratic `Pₐ=Qₐ+ζₐ hJ` therefore agrees with `F` at all points other than `a`. The quadratics `Pₐ` agree identically, and their common value `P` agrees with `F` at all eight points. Now `Qₐ=P−ζₐ hJ` vanishes at `a` and is nonzero at each other rational point. Outside the support it equals `F`. At every other member `b` of the support it equals `(ζ_b−ζₐ)Aᵢ(b)≠0`. A binary quadratic over `k` with one rational zero splits into two rational linear factors. Here the only possible zero is `a`, so `Qₐ` is a nonzero multiple of `Lₐ²`. This would put six distinct squares `Lₐ²` in the two-dimensional space spanned by `P,J`. Any three distinct squares are independent because their coefficient vectors lie on the nonsingular quadratic Veronese conic in characteristic seven. This contradiction proves the lemma, including tuples with a common factor before reduction.

### Short proof in degree six

For the original degree-six construction, the finite-field obstruction also has a direct proof. Every nonzero binary sextic has nonzero value at at least two of the eight rational points. If two summands have nonempty disjoint supports, select two points on each. For the pair `a,b` from one support, the contact identities express `F−ζₐAᵢ` and `F−ζ_bAᵢ` as multiples of `Lₐ⁶` and `L_b⁶`. The two labels must differ. Eliminating `Aᵢ` puts `F` in the span of these two pure sixth powers. The other pair puts `F` in a second such span. Any four distinct pure binary sixth powers over `F₇` are linearly independent by the Vandermonde determinant. Indeed all binomial coefficients of degree six are units, and the point at infinity is handled by the top coefficient. The two spans therefore have zero intersection, contradicting that `F` is nonzero. If only one summand has support, the others vanish as forms and the identity gives `F=ζAᵢ`. This proof works before any common factor is cancelled.

## Following one parameter between the two points

Use a rational change of coordinate to send the specified parameters to `0,∞`. Dehomogenize each form to a polynomial in `t`. Let `v(7)=1` and, for real `s`, set

```
w_s(H) = min_j (v(hⱼ) + j s),        H(t)=Σ hⱼ tʲ,     w_s(0)=+∞.
```

For every rational `s=m/n`, use `πⁿ=7` in the totally ramified extension of `Q₇` given by this Eisenstein equation. Substitute `t=πᵐu`, homogenize again to degree `d`, and scale all coefficients by one common power of `π` until all are integral and at least one is a unit. Apply the finite-field result to the reduction, including any common factor. The paper lemma applies up to degree eight and the two verifications below cover reduced degrees nine through twelve. Among the thirty choices of `i` and of `ζ` in the six roots of unity in `Q₇` there is exactly one for which

```
w_s(Aⱼ) > w_s(F)   for all j≠i,       w_s(F−ζAᵢ) > w_s(F).
```

The six roots lift the six elements of `F₇*` uniquely by Hensel's lemma. The inequalities themselves imply `w_s(Aᵢ)=w_s(F)`, and distinguish the six roots because two different ones have unit difference.

These labels cannot change with `s`. Each finite function involved is continuous piecewise affine with integer slopes and integer intercepts. Order comparisons can change only at rational breakpoints. Every irrational `s` has a neighborhood on which all comparisons coincide with those at a rational value, including any equality on an interval. The thirty labels therefore give a partition of the entire real line by disjoint open sets. Connectedness forces a single label. For sufficiently positive `s` the constant coefficient selects the label of the primitive point at zero. More explicitly, if its nonzero coordinate is `Aᵢ(0)=εF(0)`, then `Aⱼ(0)=0` for `j≠i` and `(F−εAᵢ)(0)=0`, so the displayed strict inequalities hold for `(i,ε)`. For sufficiently negative `s` the top-degree coefficients give the label at infinity by the same argument in the reversed polynomials. Distinct coordinate points have distinct labels, proving the theorem.

## Verification in degrees nine through eleven

For a tuple with the common factor removed the preceding argument up to `Lₐ⁶ | F−ζₐAᵢ` holds in any degree. For `d≤11` injectivity of the labels on each support still holds. For every partition into two to five supports of size at most six, enumerate every injection of sixth-root labels within each group. One support alone is impossible since it would have eight labels. Some nonzero forms might have empty value support. Omitting those forms relaxes the necessary conditions and preserves an exhaustive exclusion. A permutation of the summands makes the groups unordered. Scaling each `Aᵢ` by a unit lets its first label be one. The 336 transformations of `PGL₂(F₇)` preserve the conditions. All 3,836 partitions give 39 orbits. Projective transformations can rescale chosen point representatives. This preserves the conditions because all evaluations compared have equal degree modulo six.

The short preliminary filter in `check.py` uses only the seven values of each `Qₐ` outside `a`. At any `b≠a` in the same group its required value is `F(b)(1−ζₐ/ζ_b)`. At each other point its required value is `F(b)`. The dual of the degree-`d−6` evaluation matrix generates homogeneous linear equations in the eight unknown values `F(b)`. A standard basis vector in their row space would force a zero value of `F`, so the pattern can be discarded.

For each surviving pattern, `jets.py` uses the full coefficients of the homogeneous binary forms. For a group `Sᵢ` it generates the equations `Aᵢ(b)=0` for `b` outside the group and the first six Taylor coefficients of `F−ζₐAᵢ` at every `a` in the group, all zero. The coefficient of `uᵏ` in `(a+u)ʲ` is `binom(j,k)a^(j−k)`. At infinity one exchanges the variables. Row reduction eliminates the coefficients of `Aᵢ` and leaves linear equations in the coefficients of `F`. Combining these constraints for all groups forces `F` to vanish at a rational point for every possible pattern. This contradicts the requirement that `F` is everywhere nonzero on the eight-point parameter set. The proof does not require that the linear conditions suffice for a solution. Finite and infinite chart positive controls construct forms satisfying a group's full six-order contact condition and check that the elimination keeps them.

## Degree twelve

Continue with the tuple of forms over `F₇` after dividing by the common factor. For a visible group, the rational function `r=Aᵢ/F` is nonconstant, since otherwise the finite-field anisotropy argument used above implies the tuple is constant in projective space. It is separable. Indeed an inseparable nonconstant function of degree at most 12 over `F₇` is the seventh power of a function of degree one. Such a function has a rational pole, whereas `F` is nonzero on all eight rational points. At each `a∈Sᵢ` the contact identity gives ramification index at least six for `r`. The different exponent is at least the ramification index minus one, including in positive characteristic. Riemann–Hurwitz for the separable map `r:P¹→P¹` gives `5 |Sᵢ|≤2 deg(r)−2≤22`. Thus each support has at most four members. Within that support one label may occur twice. Three occurrences would require a nonzero degree-12 form to have three distinct sixth-power factors.

The program `degree12.py` enumerates all those label choices and imposes the full Taylor equations as in degrees 9 through 11. Every surviving space has four or five visible groups. The surviving spaces include 460 label assignments on representatives of the projective partition orbits, representing 22,393 assignments on all the partitions after scaling each coordinate to normalize one label. For each visible coordinate, the same linear equations determine its coefficients from `F`. Uniqueness follows since the difference of two candidates has `8−|Sᵢ|` simple zeros outside its support and `6|Sᵢ|` zeros with multiplicity on it, at least 13 in total. There are 176,937 projective choices of `F` in the surviving spaces, counted with their labelled groups. The program normalizes the first nonzero coefficient in a basis of each space to one.

There is at most one coordinate whose support on the eight rational points is empty. To allow all such coordinates, fix `a∈Sᵢ`, use its affine chart and write `[k]H` for the degree-`k` Taylor coefficient there. All five other factors of `F⁶−Aᵢ⁶` are units at `a`. More explicitly the degree-six coefficient after using the known contact is

```
[6](F⁶−Aᵢ⁶) = 6 F(a)⁵ [6](F−ζₐ Aᵢ).
```

For each inactive coordinate at `a`, its sixth power contributes `([1]Aⱼ)⁶`, equal to zero or one. The visible contributions can be computed from `F`. The residue left over must be between zero and the number of hidden coordinates, inclusive. Every projective choice violates this necessary condition at one of the eight points or has `F(a)=0`. The finite check constructs local forms with zero and with one required hidden contribution as positive controls, in both coordinate charts. This proves the degree-12 finite-field exclusion.

Run the three scripts with Python 3 from this directory.

```sh
python3 check.py
python3 jets.py
python3 degree12.py
```

See [verification.txt](verification.txt) for the complete result.
