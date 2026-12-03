# Two locally soluble diagonal sextics with no rational point

For $(D,N)=(65,136012174915681)$ and $(4097,454963015536878521)$ the projective equation
$$
u^6+Dv^6=Nt^6
$$
has no rational point. It has points at every completion of the rationals. The respective missing terms in the original search are $(126,252,271)$ and $(42,168,877)$. This result excludes the two specialized fibres at all heights.

## Sixth-power classes in the pure cubic field

Choose primitive integral projective coordinates for a hypothetical rational point. Both values of $N$ are squarefree. A common prime factor of $u,v$ would divide $t$, so $\gcd(u,v)=1$. Put $\theta=\sqrt[3]D$ and $K=\mathbf Q(\theta)$. The algebraic integer $\alpha=u^2+v^2\theta$ has norm $Nt^6$. Both fields have $\mathcal O_K=\mathbf Z[\theta]$. If a rational prime $p$ divides the norm, $v$ is a unit at $p$ and every prime ideal dividing $\alpha$ above $p$ must contain $\theta+u^2/v^2$. It is therefore the unique degree-one prime ideal for that root of $X^3-D$ modulo $p$. This argument works at ramified primes as well. Its exponent in $(\alpha)$ is $v_p(N)+6v_p(t)$.

For each $p\mid N$, choose a degree-one prime ideal where the root is minus a square, and let $I$ be their product. Any solution gives $(\alpha)=I J^6$. Write the cyclic orders of the class group as $h_i$ and the class coordinates of $I$ as $a_i$. Keep precisely the allocations where $\gcd(6,h_i)$ divides $a_i$. Pick any ideal $J_0$ solving $[I]+6[J_0]=0$ and a positive generator $\delta$ of $I J_0^6$. The remaining choices of $[J]$ differ by the full 6-torsion of the class group. Take the $h_i/\gcd(6,h_i)$-th powers of the class group generators and choose reduced representatives $H_i$. For each, choose a positive generator $g_i$ of $H_i^6$. If $\epsilon$ is a norm-positive fundamental unit, all possible $K^*/K^{*6}$ classes of $\alpha$ are
$$
\delta\,g_1^i g_2^j\epsilon^k,\qquad
0\le i<6,\quad0\le j<3,\quad0\le k<6.
$$
Indeed the possible ideal exponents have exactly the indicated periods and the quotient is a unit times a sixth power. In real signature $(1,1)$ the lone sign is fixed by the positive norm of $\alpha$. The program verifies primality, squarefreeness, maximality of the power basis, class groups, signs, exact principal ideal and norm identities, and calls PARI/GP's full unconditioned class-group and regulator check, **bnfcertify**.

| $D$ | prime factors of $N$ | class group | unit | $g_1,g_2$ | allocations after class test |
|---:|---|---|---|---|---:|
| 65 | 73,317,5877540941 | $(6,3)$ | $\theta-4$ | $\theta-1,81$ | 1 |
| 4097 | 37,733,853,19666241317 | $(216,3)$ | $\theta-16$ | $9(1+\theta+\theta^2),81$ | 15 |

In the first field the sole allocation has roots $71,57,3507791666$ at the three norm primes. Its generator is $73441-15876\theta$. The second field has 81 candidate allocations before the class test.

## Direct independent check in finite residue fields

At each listed test prime $p$, the field splits into three degree-one factors. Enumerate all $(u,v)\ne(0,0)$ modulo $p$ satisfying the norm equation modulo $p$. For each of the three roots $r$, the nonzero component $u^2+r v^2$ must be in the same sixth-power coset as the proposed class evaluated at $r$. The program compares literal sets of sixth powers in $\mathbf F_p$. It always allows a zero component as a wildcard and skips a test prime for a class if an unintended generator vanishes. At a divisor of $N$, additionally impose $u^2+rv^2=0$ at the allocated root. Enumeration of the actual pairs retains their common scaling across the three components.

| $D$ | tested primes, in order | number remaining |
|---:|---|---|
| 65 | 19,43,79,139 | 108,36,18,9,0 |
| 4097 | 19,103,109,127,151,163,199,211,37 | 1620,684,513,387,279,162,99,63,36,0 |

Two planted curves in the same number fields have $N=6^6+D$ and the integral point $(u,v,t)=(6,1,1)$. In each case its generator is $36+\theta$ and its trivial twist passes every check.

## Local solubility

For the corresponding $(A,B,F)$ one has $S=A^6+B^6=A^6D$ and $N=F^6-S$. Thus the rationally equivalent equation $X^6+SW^6=NZ^6$ has $v=AW$. At each prime $p\mid 6S$, $F$ is a unit and $F^6\equiv N$ modulo $8,9$, or $p$ according as $p=2,3$, or $p>3$. Consequently $(\sqrt[6]{N},0,1)$ is a local point. At primes $p\mid N$ all $p\equiv1\pmod4$ and $-S\equiv (F\sqrt{-1})^6\pmod p$ is a nonzero nonsingular sixth power, giving a lift with $W=1,Z=0$. At any other prime $p\le397$, a direct search gives a smooth projective point. All other good primes are at least 401. The plane sextic is smooth of genus ten, so $p+1-20\sqrt p>0$ gives a point on its reduction and Hensel gives a local lift. Positivity gives real points. Each smooth boundary point can also be perturbed locally with all coordinates nonzero.

## Reproducing the certificate

Run the following in this directory with PARI/GP 2.17 and Python 3. The finite verifier uses only the standard library.

```bash
gp -q -f generators.gp > generators-replay.jsonl
cmp generators.jsonl generators-replay.jsonl
python3 verify.py
python3 local_points.py
```

The two scripts generate the finite checks from the coefficients. The file [verification.txt](verification.txt) records the independent sieve and both controls. [Generators](generators.gp) · [Class representatives](generators.jsonl) · [Residue verifier](verify.py) · [Local verifier](local_points.py).
