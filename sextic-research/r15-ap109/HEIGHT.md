# A proven lower bound for the sixth-power representative

For the AP45 twist and the generator in [the elliptic-quotient note](README.md), let $[x:y:z]$ be the primitive integral coordinates of $\beta=x+y\theta+z\theta^2$. Every rational point on $W_c$ has
$$
 \max(|x|,|y|,|z|)>9,176,578,803.
$$
This bound concerns the sixth-power representative on the plane sextic. The earlier reported ternary-cubic height uses coordinates of $\eta$ on $T_\gamma$ and a different basis.

The ternary sextic $G$ is the $\theta^2$ coefficient of $\gamma(x+y\theta+z\theta^2)^6$ after reduction modulo $f$. At each prime below its directional derivatives have a one-dimensional common linear nullspace. Since the characteristics exceed six, translation along that direction leaves the form invariant. On a complementary plane this gives a homogeneous binary sextic. Enumerating every finite-field projective root, including the projective endpoint, gives exactly two lines of projective zeros at each prime.

| Prime | Two normalized linear forms in $x,y,z$ |
|---:|---|
| 740945129 | $686301968x+y+595098504z$ and $732919221x+y+37324372z$ |
| 22713910537 | $15357431915x+y+4846921438z$ and $17630385481x+y+2959020344z$ |

Choosing one linear congruence at each prime gives four lattices of index $N$. Their bases $B_i$ use integer unimodular LLL reductions. The exact [basis matrices and operator norms](height.json) give
$$
 \max_i \|B_i^{-1}\|_\infty=18339908296531/16829761372931924273 .
$$
Consequently every vector of height at most the displayed bound has $B_i^{-1}$-coordinates of height at most 10,000 in a compatible lattice.

The program checked all coordinate boxes in these four bases. It enumerates one of the two signs projectively by taking $y>0$ or $y=0$, $x>0$. The coefficient of $z^6$ is nonzero on each form, which separately excludes $x=y=0$. For each $x,y$, complete tables of possible $z$ modulo 251 and 257 give at most one signed integer per root pair, since $2\cdot10000<251\cdot257$. When both $x,y$ vanish modulo a table prime the single possibility is $z=0$, and a table prime is used only when the coefficient of $z^6$ is a unit. Additional exact tables check the candidates, with integer evaluation by GMP for any survivors. The CRT stage retained 34,551, 40,411, 56,274 and 18,112 values after testing projected directions against the auxiliary primes. Subsequent residue tests removed all of them. [First box](row45-0.log) · [Second box](row45-1.log) · [Third box](row45-2.log) · [Fourth box](row45-3.log)

For the planted progression $(1,4,7)$ choose $\gamma=18-16\theta$. The same form construction and CRT with primes 103 and 197, both divisors of $1^6+4^6+7^6$, give the expected point $\beta=1$. The control uses the lattice containing the known point, checks its entire coordinate box of height 16, and recovers one primitive point. [Control](planted.log)

Reproduce with Python 3, SymPy, PARI/GP and C++17 with GMP.

    python height.py
    g++ -std=c++17 -O3 scan.cc -o /tmp/row45-sextic-height -lgmpxx -lgmp
    for i in 0 1 2 3; do /tmp/row45-sextic-height 10000 < row45-$i.in; done
    /tmp/row45-sextic-height 16 < planted-0.in
