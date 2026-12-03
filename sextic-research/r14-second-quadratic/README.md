# The 42, 168, 877 sextic is everywhere locally soluble and has no rational point

Set $m=4097=17\cdot241$ and
$$D=877^6-4097\cdot42^6=454963015536878521=37\cdot733\cdot853\cdot19666241317.$$
The smooth projective genus-ten curve
$$C:\quad u^6+m v^6=D t^6$$
has points over $\mathbf R$ and over every $\mathbf Q_p$, but no rational point. Since $42^6+168^6=4097\cdot42^6$, this rules out the entire indicated specialization of the signed-cubic construction at every rational height. [Compact coefficient certificate](compact.jsonl) · [Verifier](verify.py) · [Local points](places.json)

## Eight norm identities give the global obstruction

Suppose $(u:v:t)\in C(\mathbf Q)$ and choose primitive integers. The squarefree value of $D$ implies $\gcd(u,v)=1$: if $p$ divides both, its valuation on the left is at least six, forcing $p\mid t$.

Let $\omega=\sqrt{-4097}$ and $K=\mathbf Q(\omega)$. Its maximal order is $\mathbf Z[\omega]$ with discriminant $-16388$. Its only units are $\pm1$. Set $\alpha=u^3+v^3\omega$. The ideals $(\alpha)$ and $(\bar\alpha)$ are relatively prime. Indeed, a common prime ideal above $p\nmid2m$ would divide both $2u^3$ and $2v^3\omega$, contradicting $\gcd(u,v)=1$. At $p=2$ both $u,v$ cannot be odd: the left side of the sextic would be $2\bmod8$ while the right side is $0$ or $1\bmod8$. Thus the norm is a 2-adic unit. If $p=17$ or $241$ and $p\mid u$, then the left side has valuation exactly one because $m$ is squarefree and $v$ is a unit; the right side has valuation a multiple of six. Hence $u$ and the norm are units there.

Every prime $p\mid D$ splits in $K$; the roots are also verified directly in the coefficient certificate. The product $(\alpha)(\bar\alpha)=(D)(t)^6$ implies
$$(\alpha)=I\,\mathfrak a^6,$$
where the integral ideal $I$ selects exactly one prime above each $p\mid D$. There are sixteen such choices.

The class number of $K$ is 32. This can be checked without a number-field package: enumerate primitive reduced positive forms $[a,b,c]$ of discriminant $-16388$ with $|b|\le a\le c$, taking $b\ge0$ if $|b|=a$ or $a=c$. The bound $a\le\sqrt{16388/3}$ makes this finite. The verifier lists the 32 forms. In particular the class group has no 3-torsion. [Forms and integer computations](verified.json)

Each row of the compact certificate is an integer pair $(a,b)$ giving $\gamma=a+b\omega$ of norm $D^4$. The verifier independently checks $\gcd(ab,D)=1$. At every $p\mid D$, the root $r=-a/b\bmod p$ specifies the prime at which $\gamma$ vanishes; on the conjugate component the value is $2a\ne0$. Consequently $(\gamma)=I^4$ for that orientation. The eight rows and their conjugates have distinct orientation vectors and cover all sixteen $I$.

For the resulting $\gamma$,
$$ (\alpha/\gamma)=\big(I^{-1}\mathfrak a^2\big)^3.$$
As the class group has no 3-torsion, $I^{-1}\mathfrak a^2$ is principal. Both possible units are cubes, so $\alpha/\gamma=z^3$ for some $z\in K^\times$.

Fix a prime $p\mid D$. In the conjugate component where $\gamma$ is a unit, $\alpha$ also is a unit. At the component corresponding to $I$ both $\gamma$ and $\alpha$ vanish modulo $p$. The respective unit-component residues are therefore $2a$ and $2u^3$. It follows that $z$ is a unit at that component, and reduction gives
$$u^3/a\in(\mathbf F_p^\times)^3.$$
In particular $a$ must be a cube modulo $p$. No integrality of $z$ on the component where $\gamma$ vanishes is used.

The following powers give a contradiction in every case. Conjugating $\gamma$ preserves $a$.

| Coefficient row | $p$ | $a^{(p-1)/3}\bmod p$ |
|---:|---:|---:|
| 0 | 37 | 10 |
| 1 | 37 | 26 |
| 2 | 733 | 425 |
| 3 | 733 | 425 |
| 4 | 37 | 10 |
| 5 | 37 | 26 |
| 6 | 733 | 307 |
| 7 | 733 | 307 |

This proof needs only the eight integer pairs, elementary modular arithmetic and the classical correspondence between reduced binary quadratic forms and imaginary quadratic ideal classes. The command below checks the numerical certificate in plain Python.

~~~sh
python verify.py --compact
~~~

## Full sixth-power ideal descent and a planted point

PARI/GP independently certifies $\mathrm{Cl}(K)\simeq\mathbf Z/16\oplus\mathbf Z/2$. For every orientation $I$, enumerate the four classes $[\mathfrak j]$ satisfying $6[\mathfrak j]=-[I]$, and form a generator $\delta$ of $I\mathfrak j^6$. The selected ideals $\mathfrak j$ are supported at $3,17$, away from the four norm primes. Replacing $\delta$ by $\pm\delta$ includes all units. Every primitive solution must satisfy $\alpha=\pm\delta z^6$ for one of these 128 twists, with $z\in K$. At $p\mid D$ the same argument on the nonzero component requires the real coefficient of $\delta$ to be a cube. Testing 37 first and 733 second eliminates 64 signed classes at each prime. [Full ideal generators](classes.jsonl) · [Reproducible PARI computation](classes.gp)

The same algorithm on the independently planted squarefree norm
$$11347^6+4097\cdot2190^6=54977046525667009\cdot19^6$$
produces 64 signed twists. Sixteen survive the norm-prime sieve and the known point is recovered on the positive-unit twist with orientation 0 and ideal-class coordinates $(13,1)$. Its exact sixth root relative to the selected $\delta$ is
$$z=\frac{1213}{1594323}-\frac{148}{27103491}\omega.$$
The verifier recomputes $\delta z^6=11347^3+2190^3\omega$ in rational arithmetic. [Planted verification](verified.json)

## Local solubility

A real point exists with $v=0$. At 2 and 3, $D\equiv1\bmod8,9$ respectively, hence it is a local sixth power. At 17 and 241 use $v=0,t=1$: $877^6\equiv D\bmod p$ and the root in $u$ is simple. At each $p\mid D$, take $v=1,t=0$ and $u\equiv(877/42)\sqrt{-1}\bmod p$. All four primes are $1\bmod4$, and $(877/42)^6\equiv4097\bmod p$, so the simple root lifts. The attached checker gives nonsingular points at all 73 remaining good primes up to 397. For a good prime $p\ge401$ the genus-ten Weil bound $p+1-20\sqrt p>0$ supplies a point, and smoothness lifts it to $\mathbf Q_p$. [Local verifier](places.py) · [Witnesses](places.json)

Recompute the extended certificates with the commands below. The compact and local verifiers use only the Python standard library.

~~~sh
gp -fq compact.gp > compact.jsonl
gp -fq classes.gp > classes.jsonl
python verify.py
python places.py
~~~
