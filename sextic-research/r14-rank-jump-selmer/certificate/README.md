# A quadratic-field obstruction at all heights

For the Segre specialization $(A,B,F)=(42,168,877)$, put $d=1+4^6=4097$ and $T=877^6-4097\cdot42^6=454963015536878521$. The smooth projective sextic

$$u^6+d v^6=Tz^6$$

has no rational point. Its local solubility is recorded independently in the [seed's local certificate](../../r14-segre-rank-jumps/breadth1000/local-certificate.json). Replacing $v$ by $42W$ gives the original specialized equation. The proof applies to arbitrary rational projective coordinates.

## Norm and ideal classes

The ring of integers of $K=\mathbf Q(\sqrt{-4097})$ is $\mathbf Z[\sqrt{-4097}]$, of fundamental discriminant $-16388$. Enumeration of reduced primitive positive definite binary quadratic forms gives class number 32. Hence an ideal with principal cube is principal. The only units are $1,-1$, both cubes.

Suppose primitive integral $u,v,z$ give a point. No prime can divide both $u,v$. Indeed $T$ is squarefree, so divisibility of $u^6+dv^6$ by $p^6$ implies $p\mid z$. Let $\alpha=u^3+v^3\sqrt{-4097}$. Its norm is $Tz^6$, with

$$T=37\cdot733\cdot853\cdot19666241317.$$

The four primes split and none divides $2d$. At a split prime $p$, a common prime-ideal divisor of $\alpha,\bar\alpha$ would divide $2u^3$ and $2v^3\sqrt{-4097}$, which is impossible since $p\nmid 2d$ and $\gcd(u,v)=1$. In particular at each $p\mid T$ exactly one of the ideals over $p$ occurs with valuation $1\bmod 6$, and the other has valuation zero. At every split prime outside $T$, both ideal valuations are multiples of 6. At ramified and inert primes outside $T$, the norm formula makes the ideal valuation respectively $6v_p(z)$ and $3v_p(z)$. Here 2 and the prime divisors of $d$ all ramify. Thus the choices of embedding at the four primes specify the entire principal ideal of $\alpha$ modulo cubes.

For each $p\mid T$, the verifier gives an explicit $\gamma_p=a_p+b_p\sqrt{-4097}$ with norm $p^{e_p}$, $e_p\equiv1\bmod3$, and $p\nmid a_pb_p$. Hence its ideal is a power of exactly one prime over $p$. Choosing $\gamma_p$ or its conjugate independently gives 16 products $g$. For one of them $(\alpha/g)$ is an ideal cube. The class number and unit calculation prove $\alpha/g\in K^{*3}$.

## Two unit tests

Fix $p\mid T$. On the embedding where $g$ is a unit, the corresponding factor $\alpha$ is a unit and $\bar\alpha$ vanishes modulo $p$. Their sum is $2u^3$, so $g/2$ is a nonzero cube in that residue field. If the chosen generator is $a_p+s_pb_p\sqrt{-4097}$, the unit embedding sends $\sqrt{-4097}$ to $a_p/(s_pb_p)$ modulo $p$. All computations therefore take place in the prime field. Of the 16 signs, eight survive at 37. None of those eight survives at 733.

The script checks the primality, discriminant, class number, every ideal-generator norm and the unit tests from exact integers. Two planted positive controls use the same field. The actual sign allocation survives every support-prime test for $(u,v,z)=(1,4,1)$ and $(7134,8605,19)$, each with its own $T=(u^6+4097v^6)/z^6$. The second control exercises nonintegral affine coordinates and a denominator prime.

Run the verifier with Python 3 from this directory. Python's standard library suffices.

    python3 check.py
