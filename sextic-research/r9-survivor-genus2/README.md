# Cubic ideal descent on the twenty remaining slopes

For the fixed residual $N=131944506981915861938433$, all twenty everywhere-locally-soluble genus-46 fibres left in the height-one-million cube-slope search have **no rational point**. These are twenty Hasse-principle failures in the family. The ambient equation $x^6+y^6+z^6=Nw^6$ remains open.

Write a reduced positive slope as $s=a/b$. The simultaneous homogeneous equations are

$$b(X^3+Y^3)=aZ^3,\qquad X^6+Y^6+Z^6=NW^6.$$

A rational point has $Z\ne0$ because at $Z=0$ one has $Y=-X$ and $2X^6=NW^6$, incompatible with $v_{103}(N)=1$. Also $W=0$ is impossible over the reals. Put $x=X/Z$, $y=Y/Z$, $w=W/Z$, $v=b(x^3-y^3)$, $C=a^2+2b^2$ and $L=2Nb^2$. Then

$$v^2+C=Lw^6,\qquad x^3=(a+v)/(2b),\qquad y^3=(a-v)/(2b).$$

The first equation gives a finite list of cube classes in an imaginary quadratic field. The last two equations constrain those classes at individual primes. This construction allows arbitrary denominators and either sign for $x,y$.

## Enumerating all global cube classes

Write $C=h^2d$ with $d$ squarefree. In $K=\mathbb Q(\sqrt{-d})$ set $\alpha=v+h\sqrt{-d}$. Its norm is $Lw^6$. It suffices to list $\alpha$ in $K^*/K^{*3}$. The fields in the certificate all have $d>3$, so every unit of their ring of integers is a cube.

For each rational prime $p$ put $\nu=v_p(L)$. The following rules give the exponents modulo three in $(\alpha)$, using normalized prime ideal valuations.

* At a ramified prime the exponent is $\nu\bmod3$. At an inert prime it is $\nu/2\bmod3$, which requires $\nu$ even. These follow from the residue degrees in the norm.
* At a split prime write $r,s$ for the two exponents and $\kappa=v_p(2)+v_p(C)/2$. One has $r+s=\nu+6v_p(w)$. If $r\ne s$, their minimum is $\kappa$ since $\alpha-\bar\alpha=2h\sqrt{-d}$. The residues are therefore $(\kappa,\nu-\kappa)$ or its reversal. If $r=s$, their common residue is $\nu/2\bmod3$ with $\nu$ even.
* At odd split $p$ the equal case additionally requires either $\nu\equiv2\kappa\bmod6$ or the unit part of $L$ to be a square modulo $p$. Indeed $r=s\le\kappa$. Equality gives the congruence, while for $r=s<\kappa$ the unit reductions of $\alpha$ and $\bar\alpha$ are equal and their product is a square. Using both cases without this sharpening already suffices for the main ideal-class obstruction at slope $481417/688744$.
* Away from $2LC$ both exponents are zero modulo three. This includes primes at which $w$ has a pole.

Build an integral ideal $I$ by using each allowed exponent in $\{0,1,2\}$. The class of $(\alpha)$ can occur only as $IJ^3$ where $[I]+3[J]=0$. Enumerate all such $[J]$ using the PARI-certified cyclic class group decomposition. Choose a reduced ideal representative for each $[J]$. Since $IJ^3$ is principal, take any generator $\beta$. Replacing $J$ by a principal multiple changes $\beta$ by a cube up to a unit. Conversely, whenever an actual $\alpha$ gives the selected exponent residues, $(\alpha)/I$ is a cube ideal, so this procedure includes its class. The list can contain classes that satisfy only the ideal conditions. The proof only needs completeness.

The script uses `bnfcertify` on the quadratic field, obtains the prime class coordinates with `bnfisprincipal`, and directly checks that the class vector of every $IJ^3$ is zero before taking its generator. Its output records $\beta=(g+j\sqrt{-d})/t$ as the integer triple $[g,j,t]$. For every one of the 770 listed representatives the norm divided by $L$ was independently verified to be a rational cube.

For slope $481417/688744$ no compatible ideal class occurs. Here $d=C=1180498922961$ and the cyclic invariants are $(449850,2)$. In the projection of the first class coordinate modulo 3, the only forcing prime is 103. Its class coordinate is $382385\equiv2\bmod3$ and must occur with sign $\pm1$. The coordinates at 13033379 and 32762407735103 are $442038$ and $291594$, both zero modulo 3. The ramified primes have order dividing two and inert prime ideals are principal. This already excludes this particular fibre without checking residue characters.

### An explicit unramified cubic character

One can independently prove the $481417/688744$ exclusion with a single cubic polynomial. Put

$$f(X)=X^3-232311 X-165058848,\qquad D=-4721995691844=-4C.$$

Reducing modulo 103 shows that $f$ has no root and hence is irreducible. Let $\theta$ be a root. Its polynomial discriminant is $381^2D$. The element $(\theta^2-27\theta-155001)/381$ is integral, with characteristic polynomial $Y^3+Y^2-32991Y-457524327$. Together with $1,\theta$ it spans an integral lattice of discriminant $D$. As $C=3\cdot393499640987$ is squarefree and $-C\equiv3\bmod4$, the only possible further index, 2, would leave a field discriminant congruent to 3 modulo 4. Thus the cubic field $M$ has discriminant exactly $D$, which is also the fundamental discriminant of $K=\mathbb Q(\sqrt{-C})$.

The splitting field $H$ of $f$ has Galois group $S_3$ and quadratic subfield $K$. The $S_3$ discriminant identity $|\mathrm{disc}(H)|=|\mathrm{disc}(M)|^2|\mathrm{disc}(K)|$ follows from the conductor-discriminant formula, since the regular representation is the direct sum of the trivial and sign representations and two copies of the standard representation. Comparing it with the tower formula gives relative discriminant of norm 1 for $H/K$. The cyclic cubic extension $H/K$ is therefore everywhere unramified and its Artin map factors through $\mathrm{Cl}(K)$.

The primes 103, 13033379 and 32762407735103 all split in $K$. The first gives a nonidentity Frobenius of order 3, by irreducibility of $f$ modulo 103. The others have trivial Frobenius, by their three distinct linear factors recorded in `cubic_field.py`. The other primes of $2LC$ are 2, 3, 7, 251 and 393499640987. The primes 7 and 251 are inert in $K$ and their ideals are principal. All remaining ones ramify in $K$ and their ideal classes have order dividing 2. At 103 the ideal exponent difference must be $\pm1\bmod3$ by the split-prime rule. Hence the Artin image of $(\alpha)$ would be nontrivial, contradicting principality. The elementary polynomial, norm and splitting checks are reproduced by `python cubic_field.py`.

## Testing cubic residue characters

For each good prime $p\ge5$ used here, $p\nmid LC$. If $w$ is integral then $v$ is integral. Enumerate $v_0\bmod p$ subject to the three necessary reduction tests

$$\frac{a+v_0}{2b},\frac{a-v_0}{2b}\in\mathbb F_p^3,\qquad
\frac{v_0^2+C}{L}\in\mathbb F_p^6.$$

The power sets include zero. Cubic characters on the two possible quadratic residue algebras give the following tests.

* When $p\equiv1\bmod3$ splits in $K$, choose $r^2=-d\bmod p$ and write $\chi(z)=z^{(p-1)/3}$. A reduction with $v_0+hr\ne0$ permits $\chi(v_0+hr)$. If $v_0+hr=0$, the conjugate component is a unit. Its character and the norm give the permissible unit-part character as $\chi(L)/\chi(v_0-hr)$. This works for every possible positive valuation of $w$.
* When $p\equiv2\bmod3$ is inert, work in $\mathbb F_{p^2}=\mathbb F_p[r]/(r^2+d)$. The character is $(v_0+hr)^{(p^2-1)/3}$. All nonzero rational constants are cubes in this residue field, so the denominator $t$ has trivial character whenever $p\nmid t$.
* A pole of $w$ forces $v\sim\pm\sqrt L\,w^3$, because $L$ is a unit. For $(a\pm v)/(2b)$ to be cubes, $N/2$ must then be a sixth power modulo $p$. In that case the possible pole character is $\chi(2b)$ at a split prime and 1 at an inert prime. Both signs coincide because $-1$ is a cube.
* If $p\mid t(g^2+dj^2)$, the implementation retains the candidate at that prime without testing it. This avoids assuming a chosen cube-class representative is locally a unit.

For every other representative compare $\beta$'s cubic character with the set just enumerated. If $\alpha/\beta$ is a cube in $K$, the characters must agree. Primes at which the character gives no information may be omitted. These tests, through $p=397$, leave four candidate classes on two fibres. Seventeen fibres lose all their remaining candidates here, in addition to the single empty global ideal list.

**The last two fibres.** At $p=103$ there is a split root $r^2=-d$, $v_p(L)=1$ and $p\nmid C$. A pole of $w$ would make $v_p(Lw^6-C)$ negative and odd, which cannot occur for $v^2$. Consequently $w$ is integral and $v\equiv\pm hr\bmod103$. One component of $\alpha$ is a unit, with residue $2hr$ at its embedding, and the other has valuation $1+6v_p(w)$, which is nonzero modulo three. A unit component of $\beta$ must therefore match the unit component of $\alpha$ in that same embedding. Its cube symbol must be $(2hr)^{34}\bmod103$.

| Slope | Cube cosets before local tests | After good primes | Unit residues of the remaining representatives at 103 | Their $34$th powers | Required |
|---|---:|---:|---|---:|---:|
| $208557/727160$ | 144 | 2 | 24, 79 | 1 | 46 |
| $828688/977357$ | 24 | 2 | 53, 50 | 56 | 46 |

Thus all twenty fibres lack rational points, while every one has points at every completion by the separate local certificates. The separate primitive local exclusions and bounded slope enumeration together imply that the fixed seed has no positive rational completion with slope numerator and denominator both at most one million. This bound is on the reduced slope, without a bound on the sextic solution's denominator or coordinate heights.

## Verification

From this directory, with the installed PARI executable at `/tmp/sextic-pari/usr/bin/gp`, run

```sh
python descent.py > class-replay.jsonl
python elements.py --fresh
python sieve.py > sieve.jsonl
python controls.py > controls.jsonl
python verify.py
```

`descent.py` performs the ordinary ideal-class test on 112 candidate slopes. `elements.py` enumerates the cube cosets on the 20 everywhere-local fibres. The `classes-*.json` files are the certified representative lists. `sieve.jsonl` contains all intermediate reductions, the classes left before 103, and the final empty survivors. `controls.py` calls `nfroots` to identify which representative equals the known $\alpha$ modulo cubes, exercising the ideal generation and the character comparison independently. All five controls preserve the exact occurring coset. They include the nonintegral triple $(1,44/5,117/5)$ and an integral triple $(1,7,4)$ at which 103 divides the target exactly once.

[Local certificates and slope enumeration](../r9-slope-map/) · [Primitive local exclusions](../r9-slope-wild/README.md) · [Independent audit](../r9-slope-audit/README.md)
