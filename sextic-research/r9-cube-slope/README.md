# Rational Fermat-cubic pencil for the 437 residuals

Fix one of the 437 positive residuals from the earlier two-term linear construction and write it as $N=c^6 N_0$ with $N_0$ sixth-power-free. The input file is [factors.jsonl](../ternary-brauer-r8/factors.jsonl). We seek positive $x,y,z\in\mathbf Q$ with $x^6+y^6+z^6=N$. Set $T=(x^3+y^3)/z^3=d\lambda^3$, where $d$ is a positive cube-free integer. The pair $X=x/(\lambda z),Y=y/(\lambda z)$ lies on $X^3+Y^3=d$. The rational pencil covers every positive rational triple.

## Results

* Across 38 curves proved complete by the Cremona conductor tables, the computation rules out every positive rational lift above every one of 1,371 specified positive slopes for each of the 437 residuals. This gives 599,127 excluded slope–seed pairs, with arbitrary denominators and group coefficients. The list contains 202 slopes whose reduced numerator and denominator are both at most 50. The remaining slopes also occur explicitly in [jobs.json](jobs.json).
* In a second calculation, let the positive rational parameter $\lambda$ vary freely. Among the 7,866 pairs of a positive-rank twist (18 choices) and a residual, 3,561 pairs are excluded for every rational slope in their entire cube class by the good-reduction Mordell–Weil sieve alone. For the first $N=131944506981915861938433$ these twists are $d=15,17,20,49,75,98,169,289,484$. Adding the direct prime-power tests raises this to 4,308 excluded pairs and adds $d=19,961$ for the first residual. These figures count twist–seed pairs and overlap the first calculation.
* Direct construction produced 5,743 positive points counted by occurrence and tried 77,721 scaled triples against all 437 residuals. The primitive pair ratio had height exceeding 300 in 4,943 occurrences and reached 33,749 decimal digits. The finite congruences excluded every tested lift. Across the larger family of rational slopes the original equation stays open.
* [controls.json](controls.json) records the exact lift $164634914=1^6+(44/5)^6+(117/5)^6$, the same lift under a nontrivial rational rescaling of the candidate shape, and a mixed rank-two combination. The rank-two control has coefficients $(3,2)$, giving the shape $(214203,191021,95978)$. A genuine rank-one point with a 58-digit pair ratio and the rank-two control survive the respective unrestricted-scale Mordell–Weil tests.

## Complete curve list

For a general Weierstrass equation, put $b_2=a_1^2+4a_2$, $b_4=a_1a_3+2a_4$, $b_6=a_3^2+4a_6$. In the first Cremona table, filter by $c_4=b_2^2-24b_4=0, c_6=-b_2^3+36b_2b_4-216b_6>0$ and $2c_6$ a square. Set $t=\sqrt{2c_6}/864=d s^3$. The maps $u=(x+b_2/12)/s^2, v=(y+(a_1x+a_3)/2)/s^3$ yield $E_d:v^2=u^3-432d^2$. These conditions distinguish exactly the Fermat twists among positive-conductor curves in this table, since a rational scaling multiplies $c_6$ by a rational sixth power. The map back is $X=(36d+v)/(6u),Y=(36d-v)/(6u)$. In the other direction $u=12d/(X+Y),v=36d(X-Y)/(X+Y)$. Rational points here with $X,Y>0$ have $u\ne0$.

The downloaded input comprises 64,687 rows. SHA-256 is `d4200efe89ce8cb7874040711878fa11f04468e3181e9b8e43fd0f84ae0f1175`. The 38 selected original rows appear verbatim in [catalogue.json](catalogue.json), along with the transformed Mordell–Weil and torsion generators. There are 20 rank-zero curves, 17 rank-one curves and one rank-two curve. Torsion is trivial on the positive-rank entries. The completeness statements use the published full generators for this conductor range. [Cremona tables and allgens format](https://johncremona.github.io/ecdata/) · [original input](https://raw.githubusercontent.com/JohnCremona/ecdata/master/allgens/allgens.00000-09999)

## All group coefficients for the finite list of slopes

For every curve include all $\lambda=i/j$ with $1\le i,j\le7$ and every $T=d\lambda^3$ with reduced numerator and denominator at most 50. The 20 rank-zero curves contribute 719 slopes. Direct torsion enumeration gives the single positive point $(1,1)$ for $d=2$, whose 35 scales all fail. The other 19 curves have no positive points.

For a prime $p\nmid6dij$, the projective map on the smooth curves reduces
$$
(U:V:W)=(36d+v:36d-v:6u),\qquad O\mapsto(1:-1:0).
$$
The formulas agree at the point at infinity by taking the leading terms of $v$. For finite reduced points the first two coordinates cannot both vanish. A zero-reducing projective coordinate causes no ambiguity. If the given triple lifts $N$, then
$(iU)^6+(iV)^6+(jW)^6$ is zero or is in the class of $N_0$ modulo sixth powers at any prime $p\nmid N$. A change of projective coordinates rescales this expression by a sixth power. The code retains seeds when $p\mid N_0$, or when the numerator vanishes. If instead $p\mid c$ but $p\nmid N_0$, the same test applies to $N_0$ since $N=c^6 N_0$. Thus the good-prime computation can use primes dividing the discarded sixth-power content. Equivalently, it is seed-unramified for the normalized residual $N_0$.

For rank one all rational points are $nP$. Restrict to good primes at which the order of the reduced generator divides 5,040. For each one of the 5,040 classes $n$, intersect the bitsets of locally admissible seeds over these primes. Every intersection is empty for all 617 catalogued scales. The largest prime actually needed was 211. Each scale uses at most 20 primes. The certificates list the primes and scales in [mw-results.json](mw-results.json), verified by [mw_sieve.py](mw_sieve.py).

For rank two all rational points are $nP+mQ$. Use primes where both reduced orders divide 420 and test pairs modulo 420. All 35 scales are excluded, with at most 19 primes per scale. The largest prime actually needed was 571. [rank2-420.json](rank2-420.json) · [rank2_sieve.py](rank2_sieve.py)

## Free slope within a fixed cube class

At a good prime choose projective coordinates with at least one of $U,V$ a unit. As $\lambda$ and the physical scale vary, a lift must satisfy $N_0=(U^6+V^6)h^6+k^6$ for rational local scalars $h,k$. Put $a=U^6+V^6\bmod p$. If $a=0$ or $-a$ is a nonzero sixth power, retain all seeds as a conservative bound. Otherwise the unit coefficient and absence of cancellation ensure the valuation of a nonzero binary sum equals $6\min(v_p(h),v_p(k))$. In particular if $p\mid N_0$, its valuation between 1 and 5 excludes the seed. For $p\nmid N_0$, $h,k$ are integral and the exact residue requirement is membership of $N_0\bmod p$ in $a\{s^6\}+\{t^6\}$. Multiplication by a sixth power leaves membership invariant. It suffices to tabulate the sixth-power classes of $1+a s^6$ and of $a$. Taking these masks over the same kinds of coefficient grids gives the all-scale figures above. [free_scale.py](free_scale.py) · [free-scale.json](free-scale.json)

A separate local check can include primes of bad reduction and higher prime powers. In the $p$-integral chart $r=x/y$ (exchange $x,y$ if needed), a lift gives $1+r^3=d\,l^3$ with $l\in\mathbf Z_p$, since the exponent of $p$ in $d$ is at most two. Put $a=1+r^6$. Test the congruences modulo $q=p^k$ using all residues of $r,l$ and the primitive projective equation $a u^6+v^6=N_0w^6$. If $w$ is a unit, set $w=1$. Otherwise $u$ must be a unit and one can set $u=1$ with $p\mid w$. This second chart includes the possible common denominators of $x,y,z$. The 15 prime powers are recorded in the output. Combined with the good-reduction group sieve, **4,308 of the 7,866 positive-rank twist–seed pairs** are excluded at all slopes. For the first residual the full list is $d=15,17,19,20,49,75,98,169,289,484,961$. [local_scale.py](local_scale.py) · [local-scale.json](local-scale.json)

## Constructive search and reproduction

Use coprime $1\le a\le b\le 50$ as 774 explicit cube-sum seeds. Additionally combine all the displayed representations for cube sums 1729, 4104, 87539319 and 6963472309248, with 2–4 generating points on each curve. Each identity is verified before use. For the 38 table curves, use the rank-one multiples $0\le n\le80$ and the rank-two box $|n|,|m|\le22$. The explicit single-generator search takes multiples through 13, and the 2-, 3- and 4-generator cases use boxes of radius 18, 6 and 3. Exchanging the two Fermat coordinates identifies a coefficient vector and its negative. The scaled points and the exact search bounds appear in [jobs.json](jobs.json). The four extra generating sets have no asserted independence. Counts include repetitions across jobs and scales.

| Source | Jobs | Positive point occurrences | Primitive ratio height >300 | Largest digit count | Scaled occurrences |
|---|---:|---:|---:|---:|---:|
| Complete catalogue | 38 | 794 | 781 | 33,749 | 28,390 |
| Elementary cube sums | 774 | 3,725 | 2,945 | 307 | 26,075 |
| Multiple cube-sum representations | 4 | 1,224 | 1,217 | 907 | 23,256 |

For a primitive shape $(A,B,C)$, scale $i/j$ gives $R=(iA)^6+(iB)^6+(jC)^6$. A lift occurs exactly when $R=N_0 h^6$ with $h$ a positive integer, since $N_0$ is sixth-power-free. Recover physical coordinates by multiplying the new shape by $c/h$. First test 31 finite congruences, then exact sixth powers in PARI for any candidates. The stored output [results.jsonl](results.jsonl) includes one mid-height example for each applicable job. The number of exact tests after the modular filters happened to be zero on the 437 residuals. Positive controls exercise the full recovery path.

With Python 3, SymPy and PARI `gp` available, run from this directory. The first extraction step is optional if using the included verified catalogue. The final file check independently compares modular formulas to rational-point reductions and direct sixth-power enumeration.

```sh
python catalogue.py /path/to/allgens.00000-09999 > catalogue.json
python build.py > jobs.json
python run.py --gp /path/to/gp > results.jsonl
python mw_sieve.py
python rank2_sieve.py --period 420 --pmax 3000
python free_scale.py
python local_scale.py
python controls.py --gp /path/to/gp
python verify.py
```
