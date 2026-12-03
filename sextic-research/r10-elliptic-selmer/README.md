# Two elliptic quotients of fixed-sum ternary sextic fibres

At the fixed sum $3/2$, all 437 residuals are unconditionally excluded. A projective local obstruction rules out 431, five of the remaining six have incompatible certified 2-Selmer labels, and seed 336 has a rank-zero reciprocal quotient with trivial torsion. The compact publication subset includes only rows where complete cubic class-group and unit certification succeeded. [Unconditional statements and reproduction](PUBLISH.md) · [Compact file manifest](publish-manifest.json)

For seed 3, the locally soluble genus-31 fibre with $X+Y=7/8$ and $d=541977$ has no rational point. At the single prime 103, every locally possible source point fails a rational Kummer condition on the direct elliptic quotient. Both class-group and unit computations in this original example passed full certification. Across the 437 residuals at sum $7/8$, 433 have independently verified local obstructions. Three of the remaining four are excluded by certified elliptic descents here. The last is seed 3, where our unrestricted elliptic test forces a pair of labels and the separate cubic-field norm descent handles that pair. [Seed 3 input and local points](../r9-fixed-new/README.md) · [Fixed field certificate](seed3-fixed-field.json) · [Local audit](family-audit.txt)

For eleven additional everywhere locally soluble fixed-field fibres from the height-15 census and eight from the height-22 census, this method finds obstructions already after dropping the field condition. Some larger cubic class and unit groups still await a separate full certification. The table and certificate records distinguish the exact local calculations from this global input. [Height-15 inputs](../r10-live-census/live-15.json) · [Height-22 inputs](../r10-live-census/live-22.json) · [Field certification attempts](fields-log.txt)

## Source projections

Fix a reduced sum $s=a/b$ and put $K=32N$, $q=a^6+32b^6$. In projective coordinates the plane sextic is
\[
 Kz^6=c^6+15a^2 c^4 h^2+15a^4 c^2h^4+qh^6.
\]
The optional extra double cover requires
\[
 d\bigl(a^2(a^2h^2+3c^2)^2+32b^6h^4\bigr)
\]
to be a square. There are two cubic polynomials $f_1(u)=u^3+15a^2u^2+15a^4u+q$ and $f_2(v)=v^3+15a^4v^2+15a^2qv+q^2$. The elliptic quotients $E_i$ have equation $Y^2=K^3f_i(X/K)$. The maps are
\[
 (X_1,Y_1)=(Kc^2/h^2,K^2z^3/h^3),\qquad
 (X_2,Y_2)=(Kqh^2/c^2,K^2qz^3/c^3).
\]
At $h=0$ the first image is the elliptic identity. At $c=0$ the second image is the identity. The projective source never has $c=h=0$.

PARI's 2-cover basis consists of equations $y^2=H(t)$ and maps $(X,Y)=(A(t)/y^2,B(t)/y^3)$. For each stored set of coefficients the verifier checks the polynomial identity giving the elliptic equation. Each global label is a bit mask in the displayed basis, with its first element in the least significant bit. The zero label corresponds to $2E(\mathbb Q)$. The image of any rational point in each quotient therefore has one fixed global label at all primes. [Cover calculations](sieve.py) · [PARI 2-cover semantics](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ell2cover)

For every good odd prime in a certificate, the chosen $(t,y)$ has $y\ne0$ and satisfies the cover equation in $\mathbf F_p$, so it lifts to $\mathbf Q_p$ by Hensel. Its image specifies the localized class modulo doubles. The main calculation obtains necessary characters at every root $e$ of the elliptic cubic, from the squareclass of $X-e$. At $(e,0)$ it uses the cubic derivative and at the identity the trivial squareclass. The other verifier independently enumerates both finite elliptic groups, every double, every coset, and the source points $(c:h:z)$ on both projective charts. It intersects the *paired* cosets and obtains precisely the same allowed global label pairs. [Independent finite-group audit](verify.py) · [All small-prime point counts and masks](audit.json)

## The original locally soluble example

At 103 the 38 points on the plane sextic satisfying the extra square condition have $h=1$ and $c=\pm10,\pm21,\pm34,\pm51$. The direct quotient has one rational root $e=73$ over $\mathbf F_{103}$. Its Selmer group has two labels. The nonzero basis cover specializes at $(t,y)=(0,38)$ to $(X,Y)=(20,29)$, where $X-e=50$ is a square modulo 103. The zero label has the same character. In contrast, the character is nonsquare at every one of the 38 source points. At $c=\pm10$ its value is obtained from the derivative at $e$, since here $Kc^2=e$. Thus there is no rational point even allowing signs, zero coordinates or projective infinity. [Complete local data](seed3-fixed-field.json) · [Independent check](audit.json)

Without the extra square condition the good primes 11 and 17 force labels $(1,1)$. The ramified prime 19 allows only that same pair and the single root $c^2/h^2=7\bmod19$ among the three alternatives $1,7,17$. This last statement permits both square roots of 7. The large seed prime permits the direct label 1. [Good-prime data](seed3.json) · [Ramified-prime calculations](seed3-ramified.jsonl)

## All 437 residuals for the fixed sum 7/8

The input consists of the stored 437 normalized positive residuals in their original zero-based order. At a prime power $m=p^k$ the audit exhausts $(c,h)=(c,1)$ and $(1,h)$ with $h$ divisible by $p$. Every local projective ratio has this normalization. Write $K=p^{6t}K'$ with $0\le v_p(K')<6$. The right side of the sextic is integral in these coordinates, so $p^tz$ must be integral. The test therefore compares the entire sextic value set to the entire set of $K'$ times sixth powers modulo $m$. At a further prime with $v_p(K)$ nonzero modulo six, $p\mid h$ would make the homogeneous sextic a unit, contradicting its valuation. Its affine reduction must instead be a root of $f_1(c^2)$. The audit proves root absence by computing $\gcd(f_1(x^2),x^p-x)=1$ in the finite field. It proves primality of all 51 used primes with PARI's isprime. [Full elimination list](family-local.json) · [Independent polynomial and congruence audit](audit_local.py) · [Residual inputs](../ternary-brauer-r8/factors.jsonl)

The four survivors are 3, 39, 48 and 113. For 39 the elliptic labels already vanish at 17. For 48 use 11 and 17. For 113 use 5, 11 and 17. Full cubic class/unit certifications returned 1 for each pair of quotient models. [Seed 39](seed-39.json) · [Seed 48](seed-48.json) · [Seed 113](seed-113.json)

## Additional positive-rank candidates

Each row represents the full genus-10 plane sextic after dropping its field condition. All distinct height-15 and height-22 rows with a certified everywhere-local fixed-field cover were tested. The first four rows below also record the previous candidate set. Every ordinary prime listed is a good elliptic reduction prime. The indicated seed indices are zero-based. The group audit covers every ordinary-prime assertion below.

| Input | Sum and seed | Primes and further test |
|---|---|---|
| Earlier | $3/2$, 19 | 5, 13, 19 |
| Earlier | $15/4$, 319 | 5, 13, 19 |
| Earlier and height 15 | $5/2$, 71 | 5, 23 |
| Earlier | $7/6$, 319 | 5, 11, 17 |
| Height 15 | $14$, 241 | 13, 17, 23 |
| Height 15 | $9$, 8 | 5, 19 |
| Height 15 | $21/4$, 102 | 5, 13, 19, then the direct Cassels pairing |
| Height 15 | $6$, 283 | 5, 17, 19 |
| Height 15 | $27/4$, 29 | 5, 13, 19 |
| Height 15 | $21/4$, 3 | 5, 11, 13, 37 |
| Height 15 | $21/8$, 425 | 5, 13, 19, 37, 43 |
| Height 15 | $29/9$, 5 | The ramified prime 997 alone |
| Height 15 | $12/13$, 244 | 5, 11, 13 |
| Height 15 | $19/15$, 374 | 5, 29, 37, 67, then the direct Cassels pairing |
| Height 22 | $19$, 25 | 13 |
| Height 22 | $27/4$, 4 | 5, 13, 19 |
| Height 22 | $25/9$, 374 | 5, 13, 19, 43 |
| Height 22 | $37/9$, 5 | 5, 13 |
| Height 22 | $22/17$, 71 | 5, 13, 17, 23 |
| Height 22 | $26/17$, 71 | 5, 29 |
| Height 22 | $12/19$, 108 | 13, 17, 19, 31 |
| Height 22 | $37/22$, 182 | 5, 11, 13 |

The two Cassels calculations each give the matrix
\[
 \begin{pmatrix}0&0&0\\0&0&1\\0&1&0\end{pmatrix}
\]
on the direct quotient's three-dimensional 2-Selmer group. The rational Kummer image lies in its radical, whose labels are 0 and 1. The good primes left only $(5,1)$ for $21/4$ and $(4,1)$ for $19/15$, eliminating both. In PARI 2.17.2, the first three reduced quartics of the rank run in these two cases are the respective three single-basis-element covers. The verifier repeats the rank run with the elliptic debug setting, compares **all coefficients in order** against the saved basis, reads the pairing matrix and checks its kernel directly. There were no known nontrivial rational points supplied or found in these runs. The two Selmer elements forming the complementary off-diagonal pair are paired nontrivially. [Verifier](check_deep.py) · [Matrices and radicals](deep-audit.json) · [PARI rank and pairing documentation](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellrank)

## Kummer characters at the ramified prime

At an odd prime $p$ with $v_p(K)=1$, $p\nmid q$, and separable $f_i\bmod p$, a primitive integral source point must have $h$ a unit. Its $u=c^2/h^2$ reduces to a nonzero square root of the equation $f_1(u)=0$. Here “square” means that $u$ itself must be a quadratic residue. The second coordinate argument is $v=q/u$. Each simple root $r$ of $f_i$ modulo $p$ has a unique lift $\rho$ in $\mathbf Q_p$, giving rational local 2-torsion $(K\rho,0)$. At a nonmatching root the squareclass of $K(u-\rho)$ is specified by the odd valuation of $K$ and the residue of $(K/p)(u-r)$. At a matching root it equals the squareclass of $f'_i(r)$: divide the elliptic equation by $X-K\rho$ and observe that the remaining quadratic factor is $K^2$ times a unit congruent to $f_i'(r)$. At the exact torsion point the derivative definition gives the same rule. The reciprocal calculation uses $v$.

To evaluate a covering label even if its displayed quartic has bad reduction, work in the cubic algebra with $\rho$ a root of $f_i$. For every cover used in the exclusion at 997, and for each control, the verifier checks the exact polynomial identity
\[
 A(t)-K\rho H(t)=\big(A(0)-K\rho H(0)\big)(1+\alpha t+\beta t^2)^2 .
\]
Since $H$ is itself a square on the cover, its Kummer class at this algebraic root is represented globally by $A(0)-K\rho H(0)$. Specializing the root in $\mathbf Q_p$ yields its valuation parity and quadratic residue symbol. At 997 no pair of the two curves' global labels matches any admissible source root. The independent check enumerates all roots at 997, lifts each to precision $p^5$, and reconstructs the squareclasses from integral pairs with $v_p(f_1(c^2))=1$. Higher admissible valuations are $1+6j$ and have exactly the same matching-root character by the quotient derivative rule. [Ramified computation](ramified.py) · [Exact cubic-algebra identities and independent audit](check_deep.py) · [Output](deep-audit.json)

## Global input and control

The elliptic rank manual describes its 2-Selmer rank as unconditional. The 2.17.2 source constructs the cubic-field bnf and uses its S-units in the descent. PARI's own number-fields documentation separately prescribes full bnf certification for unconditionally verified class groups and units. This archive records that additional check explicitly. A certificate field entry ending in 1 records success. An entry ending in 0 means certification was deferred during the fast scan; a separate fields file for that tuple can record a subsequent success. The two fields are isomorphic via the identification $\rho_2=q/\rho_1$. High-discriminant computations that timed out are listed as such and should not be counted as separately certified. [Field checks](certify_fields.py) · [Successes and timeouts](fields-log.txt) · [PARI general number fields](https://pari.math.u-bordeaux.fr/dochtml/html/General_number_fields.html#bnfcertify)

For an exact positive planted point at the same sum, take $N=2^6+5^6+8^6=277833$. Then $c=-3,h=z=1$ gives rational normalized coordinates $X=1/4,Y=5/8,W=1/8$. At the three good primes 5, 11 and 17 the direct point-by-point group test tracks its actual images down to the surviving pair $(3,1)$. Both ramified primes 37 and 2503 separately force the same pair. [Control](control.json) · [Good-prime checks](audit.json) · [Ramified controls](deep-audit.json)

For a long certification of one tuple, for example $s=19$ on seed 25, use the command below with no internal timeout.

~~~sh
python certify_fields.py --job 19 1 25 --timeout 0
~~~

With Python, SymPy and PARI/GP 2.17.2, run these commands from this directory. Set the GP environment variable to the executable if it is outside PATH.

~~~sh
python family.py
python audit_local.py
python verify.py
python check_deep.py
python batch.py 15
python batch.py 22
python certify_fields.py 15
python certify_fields.py 22
~~~
