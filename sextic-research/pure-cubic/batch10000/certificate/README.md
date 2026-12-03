# Final pure-cubic descent on the 1,196 supplied endpoints

All 1,196 rows of [seeds.jsonl](seeds.jsonl) give smooth projective curves $u^6+65v^6=Nt^6$ without rational points. Here $N$ is the sixth-power-free part of $F^6-65A^6$. This certificate assumes the supplied 1,196-row input for the separate quadratic-field and initial local sieves. It exhausts the possible pure-cubic descent classes within each of those rows.

Write $\theta=\sqrt[3]{65}$. In $K=\mathbf Q(\theta)$ the integer basis is $1,\theta,\theta^2$, the class group is $(6,3)$, and the positive fundamental unit is $\theta-4$. The PARI program certifies these data, the norm factorizations and the principal ideal identities. All exponents $e_p=v_p(N)$ lie from 1 through 5. Thus primitive projective coordinates have $\gcd(u,v)=1$: any prime dividing both would also have to divide $t$. At a prime dividing the norm of $\alpha=u^2+v^2\theta$, $v$ is a unit and $\theta$ maps to $-u^2/v^2$ in the residue field. Maximality of the power basis gives at most one prime ideal with this root, necessarily degree one. Its valuation is $v_p(N)+6v_p(t)$. This includes primes 2, 3, 5 and 13 and primes of $N$ occurring with exponent above one.

For each $p\mid N$, choose a degree-one prime $P_p$ for a root that is minus a square, and put $I=\prod P_p^{e_p}$. If a point exists, $(\alpha)=I J^6$ for an integral ideal $J$. The class group has exponent 6, so $I$ is principal. Let $\delta$ be its verified positive generator. Varying $[J]$ over the class group and the norm-positive units gives precisely the following list of necessary sixth-power classes:
$$
\delta (\theta-1)^i 81^j(\theta-4)^k,\quad 0\le i,k<6,\quad0\le j<3.
$$
The first two factors are checked positive generators of the sixth powers of class-group representative ideals. The single real embedding fixes the sign. There are 1,497 principal allocations in the 1,196 rows and 161,676 initial twists.

The supplied prime routes merely select which necessary conditions to test. The verifier independently recomputes all finite tests, and asserts that every class has been eliminated. At an unramified completely split prime, its three roots give three residue coordinates of the proposed class. The verifier enumerates all pairs $(u,v)$ modulo $p$ required by the norm equation and all nonzero sixth-power cosets. Each nonzero component of $\alpha$ must match the proposed coset in the corresponding residue field. At a completely split divisor of $N$, the marked root $r$ determines the two other nonzero components up to common square scaling as $v^2(r_i-r)$, allowing the same check for very large $p$. At a prime $p\equiv2\pmod3$ away from $6\cdot65$ there is one linear factor $q$ and one quadratic factor $h^2+qh+q^2=0$. The quadratic component of $\alpha$ is $u^2+v^2h$. At a norm divisor its sixth-power character is the character of $h-q$ because $u^2=-qv^2$ modulo $p$ and every element of $\mathbf F_p^*$ is a sixth power in $\mathbf F_{p^2}^*$. On the linear factor the sixth-power character is the usual square character. A zero component is always allowed as a wildcard.

The completely split tests eliminate 1,123 endpoints. Mixed splitting eliminates 69 more. The four endpoints $(F,A)=(299,84),(6121,1764),(9229,378),(9439,1890)$ each retain a single allocation with nine twists before the prime 3. The first allocation has $\delta=89401-7056\theta$. At each of these endpoints the integer $N$ is 1 modulo 9. Each rational unit sixth power is 1 modulo 9, and $65\equiv2\pmod9$, forcing $u$ to be a unit, $3\mid v$, and $t$ to be a unit. To account for denominators in the twisting element at the unique prime above 3, note that $(1+\theta)^3=3h$ with $h=22+\theta+\theta^2$ a local unit. The elements $81$ and $h^2$ differ by a sixth power locally, since $81=(1+\theta)^{12}/h^4$. Every normalized twist is a local unit, and likewise its putative sixth-power multiplier. Enumerating all unit sixth powers in $\mathcal O_K/3$ leaves three twists. The enumeration in $\mathcal O_K/9$ leaves zero. The multipliers are allowed to range over the entire integer ring modulo 9.

Run the following in this directory with PARI/GP 2.17 and standard Python 3:

```bash
python3 generate.py
gp -q -f classes.gp > twists-replay.jsonl
cmp twists.jsonl twists-replay.jsonl
python3 verify_batch.py
python3 audit_extensions.py
```

[Prime routes](routes.jsonl) · [Class representatives](twists.jsonl) · [Independent verifier](verify_batch.py) · [Verified output](verification.txt)

A second verification repeats the quadratic field computations in the basis of a primitive cube root of unity. It reproduces exactly the surviving twists for all 70 executed mixed-field steps. Separately, it reconstructs unit sixth powers in the ramified integral algebra and agrees on all eight terminal reductions. [Independent extension-field audit](audit_extensions.py) · [Output](audit.txt)
