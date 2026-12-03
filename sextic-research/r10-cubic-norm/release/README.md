# Three locally soluble plane cubics with no rational point

For each row below let $C=32N$ and

$$F(M,B)=M^3+15a^2M^2B+15a^4MB^2+(a^6+32b^6)B^3.$$

The smooth plane cubic $F(M,B)=CY^3$ has points over $\mathbb R$ and every $\mathbb Q_p$, and no point over $\mathbb Q$. Each example therefore gives an element of order three in the Tate–Shafarevich group of its Jacobian. Its index is also three.

| Seed | $a/b$ | $N$ | Prime or primes giving the descent contradiction |
|---:|---:|---:|---|
| 3 | $7/8$ | 4290108527655447713747049 | 19 |
| 241 | $14$ | 270079648258446114840669308897 | 11 |
| 102 | $21/4$ | 31552532830106549862108641353 | 11 and 839 |

These curves are quotients of fixed-sum slices of $1+X^6+Y^6=NW^6$. If $X+Y=a/b$, substitution of $c=b(X-Y)$ and $Z=bW$ gives $F(c^2,1)=32NZ^6$. A rational point on the slice would therefore give a point on the listed plane cubic, with $M/B=c^2$ and $Y/B=Z^2$. The conclusion applies to these three specified ratios at all coordinate heights. It leaves open the unrestricted five-to-one sixth-power problem.

## Local points

The proof of local solubility uses the plane cubic directly. Put $f(T)=F(T,1)$. It is separable, and $C\ne0$. For $p\nmid 3C\,\mathrm{disc}(f)$ the given projective model is smooth modulo $p$. Its genus is one, so $p+1-2\sqrt p>0$ gives a smooth point over $\mathbb F_p$, which lifts by Hensel. Over the reals take $M=0,B=1$ and the positive real cube root for $Y$.

All remaining primes are factored and covered individually in `cases.json`. There are exactly 6, 10 and 8 exceptional primes in the three rows. Each finite witness is one of the following.

* `value` gives coprime integers $M,B$ for which $F(M,B)/C$ is a cube in $\mathbb Q_p$. The verifier tests the valuation modulo three and the unit residue. At 3 a unit is a cube exactly when it is $\pm1\bmod9$. At $p\ne3$ a unit is a cube if and only if its reduction is.
* `simple` gives a simple root $r$ of $f$ modulo $p$. Lift it to a root in $\mathbb Z_p$ and take $Y=0$, $B=1$.
* `infinity` certifies that $C$ is a cube in $\mathbb Q_p$, giving a point with $B=0$.

The verifier checks each polynomial discriminant and the complete factorizations of $3C\,\mathrm{disc}(f)$. Its prime certificates recursively supply the factorization of $p-1$ and the order-$p-1$ test for a generator; it uses trial division for primes below 100.

## Global ideal descent

Let $\theta$ be a root of $f$ and $K=\mathbb Q(\theta)$. PARI/GP certifies the following fields and class groups with `bnfcertify`.

| Seed | Field discriminant | $[\mathcal O_K:\mathbb Z[\theta]]$ | Class group order | Unit rank |
|---:|---:|---:|---:|---:|
| 3 | $-42565928063508$ | 16 | 10 | 1 |
| 241 | $6122933591443092$ | 16 | 2 | 2 |
| 102 | $794012027356258092$ | 16 | 4 | 2 |

No $C$ is a rational cube, as follows from the supplied factorizations. A putative rational point has $B\ne0$; scale to coprime integers $M,B$ and rational $Y$. The element $\alpha=M-\theta B$ is integral and $\operatorname{Norm}(\alpha)=CY^3$.

At an odd $p$ the power basis has index prime to $p$. If $p\mid B$, every ideal over $p$ sees $\alpha$ as a unit. Otherwise only the prime ideal given by the linear factor $\theta\equiv M/B\bmod p$ can divide $\alpha$. Dedekind factorization gives a single such prime, of residue degree one, including at a multiple root. Its exponent is $v_p(C)+3v_p(Y)$. In particular no primes away from $2C$ occur in the exponent vector modulo three. At 2 we allow **every** distribution satisfying $\sum f_{\mathfrak p} e_{\mathfrak p}\equiv v_2(C)\pmod3$, where $f_{\mathfrak p}$ is the residue degree.

The file `cases.json` lists algebraic elements as $[u,v,w,d]$ for $(u+v\theta+w\theta^2)/d$. The verifier factors their principal fractional ideals and checks every nonzero exponent modulo three. The elements labeled `beta` cover the odd-prime choices. Where necessary the one dyadic element cycles through the three possible distributions above 2. The checker independently enumerates the permitted exponent vectors and checks coverage. There are 9, 2 and 9 such vectors in the three examples.

After dividing by the matching representative the ideal is a cube. Because every class group has order prime to three, the cube-root ideal is principal. Its generator leaves a unit factor modulo cubes. Each cubic field contains only the roots of unity $\pm1$, both cubes. Dirichlet's unit theorem therefore gives unit quotients of orders 3, 9 and 9. The stored virtual unit generators have cube ideals, and independence of their cubic residue characters at good split components proves that they span. This gives respectively 27, 18 and 81 candidate cube classes.

## Local characters of global candidates

At a finite prime use the cubic character of the *leading unit* after removing the local uniformizer power. If the prime is unramified above $p$, the rational uniformizer $p$ suffices. Cube-equivalent elements give the same character. The verifier lifts a simple linear root of $f$ modulo a sufficient power of $p$. At a complementary quadratic factor it divides by the lifted linear factor, so it also works with representatives whose numerator or denominator vanishes modulo $p$.

**Seed 3.** At 19 the three roots are $7,1,17$. If the chosen root is $j=M/B\bmod19$, the other two components reduce to $B(j-r_1)$ and $B(j-r_2)$. Taking their ratio cancels $B$. The virtual unit and dyadic generator each have constant cubic character on the three embeddings, so they cancel as well. With $\chi(t)=t^6\bmod19$ the checks are

| Chosen $j$ | Other roots $(r_1,r_2)$ | $\chi((j-r_1)/(j-r_2))$ | Character of the candidate ratio |
|---:|---|---:|---:|
| 7 | $(1,17)$ | 1 | 11 |
| 1 | $(7,17)$ | 7 | 11 |
| 17 | $(7,1)$ | 7 | 1 |

**Seeds 241 and 102.** At each comparison prime $p$, $p\equiv2\bmod3$ and $f$ has a unique simple linear factor and an irreducible quadratic factor. The exponent of $p$ in $C$ is one. It follows that $M/B$ must reduce to the linear root $r$. In the quadratic component, $\alpha$ reduces to $B(r-\theta)$. Every nonzero element of $\mathbb F_p$ is a cube, so the character of $B$ is trivial. The local target is the character $(r-\theta)^{(p^2-1)/3}$ in $\mathbb F_{p^2}$. Write each field element as $(u,v)$ for $u+v\theta$.

| Seed | $p$ | $r$ | Quadratic defining polynomial | Target | Candidate count |
|---:|---:|---:|---|---|---:|
| 241 | 11 | 1 | $T^2+4T+9$ | $(9,2)$ | $18\to0$ |
| 102 | 11 | 5 | $T^2+9T+5$ | $(9,7)$ | $81\to27$ |
| 102 | 839 | 126 | $T^2+29T+310$ | $(531,731)$ | $27\to0$ |

These contradictions exhaust every rational point. The rational class of a line intersects a smooth plane cubic in degree three. Its genus-one torsor class is nonzero because it has no rational point, and belongs to the Tate–Shafarevich group by the independent local proof. Its period divides three and divides its index, which also divides three.

## Reproduction and files

Run `python verify.py` for an immediate standard-library check of all local witnesses, ideal-allocation coverage, independence of virtual units, and residue character contradictions. With PARI/GP 2.17.2 installed, run

~~~sh
python verify.py --gp /path/to/gp --controls
~~~

The second command also certifies all class group computations, independently factors the stored fractional ideals, and checks eight positive controls. Each control uses the original number field but replaces $C$ by $F(M,B)$ for known coprime $M,B$. The controls include nonintegral affine coordinates, and the occurring cube class is confirmed by recovering a root in $K$ and cubing it exactly. Specifying `--just 3`, `--just 241` or `--just 102` selects one example.

* `cases.json` contains all curve data, algebraic elements, ideal coordinates, and local witnesses.
* `primes.json` contains the recursive primality certificates.
* `verify.py` checks local points, cubic characters, and allocation coverage, and invokes the optional GP checks.
* `verify.gp` checks irreducibility, the maximal-order index, class groups and fractional ideals.
* `controls.gp` verifies the planted cubics.
* `results.txt` records the checked outcomes.
