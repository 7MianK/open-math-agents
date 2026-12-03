# Local densities for the unrestricted five-term equation

For $P(x)=x_1^6+\cdots+x_5^6-x_6^6$ put
$$
\sigma_p=\lim_{k\to\infty} p^{-5k}\#\{x\bmod p^k:P(x)=0\bmod p^k,\ x\not\equiv0\bmod p\}.
$$
The primitive local density product satisfies $0.00715<\prod_p\sigma_p<0.00755$. This product measures simultaneous local conditions. The global existence of a positive integral point is open.

At $p=2,3$ the sixth-power map on units has image $1+8\mathbf Z_2$ and $1+9\mathbf Z_3$, respectively, with uniform probability measure. This follows from the unit group decomposition, or Hensel and Haar invariance. Primitivity forces a unit on the right and exactly one unit on the left by reduction modulo 8 or 9. The local fractions are respectively $5/2^6$ and $5(2/3)^2(1/3)^4$ before imposing congruences above these moduli. Multiplying by the modulus gives $\sigma_2=5/8$ and $\sigma_3=20/81$.

For $p\ge5$ the primitive zeros are smooth. Let $U_p$ be the number of five-tuples of residues summing in sixth powers to 1; let $Z_p$ count the nonzero tuples summing in sixth powers to zero. Homogeneity gives $\sigma_p=((p-1)U_p+Z_p)/p^5$. In particular $U_7=30$, $Z_7=0$. To compute the table through 100,000, group target residues by their multiplicative sixth-power cosets and use five successive additive convolutions. For all $p\equiv5\bmod6$ the sixth-power map has the same distribution as the square map. The standard Gauss sum for five squares gives $U_p=p^4+p^2$ and $Z_p=p^4-1$. Both identities were checked at all such primes in the table; direct convolution over every residue checks the small primes independently.

At each good prime the projective hypersurface is a smooth fourfold. Weak Lefschetz and the hypersurface Euler characteristic give primitive fourth Betti number $(5^6+5)/6=2605$. The Weil bound in middle degree gives
$$
|p^5\sigma_p-(p^5-1)|\le2605(p-1)p^2 .
$$
For the omitted primes the sum of $|\sigma_p-1|$ is smaller than $2606/100000$, by summing $2606/n^2$ over all integers above 100,000. If this sum is at most $s<1$, the tail product lies between $1-s$ and $1/(1-s)$. Directed decimal rounding bounds the exact finite product. [Verifier](verify.py) · [Numeric intervals](verification.txt)

The two columns also give exact fixed-radius local weights. The ratio $Z_p/U_p$ gives the change in the local count when the right-hand base is a multiple of $p$. The selected-radius experiment uses the product of these ratios over its divisors $11\le p\le397$ to prioritize 4,096 coprime-to-42 bases in the interval $1,600,001$ to $2,020,590$. Each targeted base goes through the full unrestricted search. This priority order has no implication of a global solution and gives no conclusion about the other right-hand bases in that interval.

~~~sh
g++ -O3 -std=c++17 mass.cpp -o /tmp/local-mass
/tmp/local-mass 100000 > good-100000.txt
python3 verify.py
python3 select_targets.py 1600001 2020590 4096 > targets-4096.txt
g++ -std=c++20 -O3 -march=native selected.cpp -o /tmp/selected-sextic
/tmp/selected-sextic < targets-4096.txt > selected-4096.txt
~~~

The [independent replay](audit_selected.py) checks all 4,096 target decisions and repeats six complete searches using the unrestricted engine, including their per-partition counters. [Verification output](selected-audit.json)
