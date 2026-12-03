# A locally soluble plane cubic without a rational point

Let $N=4290108527655447713747049=3\cdot19\cdot Q$, where $Q=75265061888692065153457$, and $C=32N$. The smooth plane cubic

$$C Y^3=F(M,B)=M^3+735M^2B+36015MB^2+8506257B^3$$

has **no rational projective point**. This removes the entire fixed-sum $X+Y=7/8$ slice for this seed at every denominator. The plane cubic has points over every completion because the locally soluble genus-31 curve maps to it. Consequently its class has order three in the Tate–Shafarevich group of its Jacobian. [Local certificate for the source](../r9-fixed-new/README.md)

## Cubic ideals

Let $\theta$ be a root of $f(T)=F(T,1)$, and $K=\mathbb Q(\theta)$. The polynomial is irreducible. The field has discriminant $-42565928063508$, index $[\mathcal O_K:\mathbb Z[\theta]]=16$, signature $(1,1)$, and certified class group $\mathbb Z/10$. In particular there is no 3-torsion in the class group, and the units modulo cubes have order 3.

For $B=0$ a point would require $C$ to be a rational cube, contrary to $v_{19}(C)=1$. For $B\ne0$ scale $(M,B)$ to coprime integers. Then $\alpha=M-\theta B$ is an algebraic integer with norm $C Y^3$ for some rational $Y$. The valuations of this integer satisfy the displayed norm identity even when $Y$ has a denominator.

For every odd $p$ the power basis is integral at $p$, by the index formula. If $p\mid B$, then $\alpha$ is a unit at every ideal above $p$. Otherwise a prime ideal above $p$ can divide $\alpha$ only when $\theta$ reduces to $M/B\in\mathbb F_p$. By Dedekind factorization this identifies at most one prime ideal, of residue degree one, including primes ramified in $K$. Its valuation is $v_p(C)+3v_p(Y)$. Thus nonzero exponents modulo three at odd primes occur only above $3,19,Q$.

* At $3$ there is one prime, with ramification index three and residue degree one, receiving exponent $1\bmod3$.
* At $Q$ the primes have degrees one and two. The degree-one prime, with $\theta\equiv57648832211688932560281$, receives exponent $1\bmod3$.
* At $19$ the three degree-one primes are labeled by the roots $7,1,17$ of $f\bmod19$. Exactly one of them, indexed by $j\equiv M/B\bmod19$, receives exponent $1\bmod3$.
* At $2$ the primes $P,P'$ have ramification indices one and two, both with residue degree one. The norm gives $v_P(\alpha)+v_{P'}(\alpha)\equiv2\bmod3$. Allow all three pairs with this sum.

These rules make no square assumptions on $M/B$ or $Y/B$. In the original fixed-sum problem these quantities are $c^2$ and $Z^2$ respectively.

## Five explicit cube classes

The coefficient rows give five elements of $K$ in the basis $1,\theta,\theta^2$, with the last coordinate a common denominator. Factoring their principal fractional ideals checks the following data modulo three. Only the indicated ideals have nonzero exponents. [Representatives](plane-reps.jsonl) · [Independent ideal checks](verified-ideals.txt)

* For $j=7,1,17$, the element $\beta_j$ has dyadic exponents $(0,2)$ and exponent 1 at the indicated primes above $3,Q,j\bmod19$.
* The dyadic generator $\delta$ has exponents $(1,2)=(1,-1)\bmod3$ at $P,P'$.
* The element $\eta$ has cube ideal and is not a global cube, as witnessed by its nontrivial local cubic character at 19.

Dividing $\alpha$ by $\beta_j\delta^k$ for the corresponding dyadic choice leaves a cube ideal. Since the class number is coprime to three, its ideal cube root is principal. Thus its element class is that of a unit. The 3-dimensional degree of the field excludes primitive cube roots of unity, and the signature gives unit rank one. The class $\eta$ generates this unit quotient because it is nontrivial. Every possible $\alpha$ therefore lies in $\beta_j\delta^k\eta^\ell K^{*3}$ for $k,\ell\in\{0,1,2\}$.

## The contradiction at 19

For a nonzero 19-adic value, take the cubic character of its leading unit, $\chi(u)=u^6\bmod19$. The three embeddings are identified by Hensel lifts of the roots $7,1,17$. The characters of $\delta$ at all three are 7. Those of $\eta$ are all 11. Thus both elements cancel from the ratio of any two embedding characters.

If the chosen root is $j=M/B\bmod19$, the remaining two components of $\alpha$ are units. For an ordered pair of remaining roots $r_1,r_2$, their ratio reduces to $(j-r_1)/(j-r_2)$ because $B$ is invertible at 19. The two unit characters cannot agree with the candidate class, in every case.

| Selected $j$ | $(r_1,r_2)$ | Source ratio | Source symbol | Leading-unit ratio for $\beta_j$ | Candidate symbol |
|---:|---|---:|---:|---:|---:|
| 7 | $(1,17)$ | 7 | 1 | 10 | 11 |
| 1 | $(7,17)$ | 17 | 7 | 10 | 11 |
| 17 | $(7,1)$ | 3 | 7 | 7 | 1 |

This exhausts all rational points. The Python checker computes the table by lifting each root directly in integer arithmetic, including components of representatives with nonzero valuations divisible by three. It does not read PARI discrete logarithms. [Character verifier](verify.py) · [Output](verified-characters.txt)

The plane cubic is smooth in characteristic zero because $C\ne0$ and $f$ is separable. A rational projective line cuts out a rational divisor of degree three, and a smooth genus-one curve represents the zero class in its Jacobian's torsor group exactly when it has a rational point. The everywhere-soluble nonzero torsor class therefore has period and index three.

## Positive controls and reproduction

Four planted cubics use this same field and all three possible roots at 19. For each control, generate its residue-compatible ideal representative from the factorization of $F(M,B)$, enumerate the dyadic and unit transfers, and use `nfroots` to recover the unique class whose quotient by $M-\theta B$ is a cube. Each recovered root is verified by exact cubing. The controls use $(M,B)=(7,1),(1,1),(17,1),(53,2)$ and $C'=F(M,B)$. The last is a nonintegral affine point with coordinates $t=53/2$, $V=1/2$. [Control script](controls.gp) · [Results](controls.jsonl)

From this directory run

~~~sh
/tmp/sextic-pari/usr/bin/gp -fq -s 120M verify-ideals.gp
python verify.py
/tmp/sextic-pari/usr/bin/gp -fq -s 180M controls.gp
~~~

The independent ideal checker uses `nfinit` and `idealfactor` on the stored rational coefficients. The only class-group calculation is separately certified by `bnfcertify`. The optional `plane.gp` regenerates the coefficient list using tenth powers of specified ideals and a compact factorization of a unit. The stored elements are independently verifiable. The earlier square-restricted test in `sieve.py` is superseded by the plane-cubic certificate.
