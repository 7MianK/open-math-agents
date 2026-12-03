# Reusing the public seven-summand sixth-power identities

We checked the catalogue of 909 primitive identities $H^6=\sum_{j=1}^7 h_j^6$ with $7\nmid H$. Its largest $H$ is 21,934,895. Each input was checked by exact integer exponentiation. The same catalogue marks the one-versus-five and one-versus-six equations open. [Source digest](source.txt) · [Public catalogue](https://powersums.jorisperrenet.com/6th-powers/6-1-7-coprime-7/)

| Construction | Candidates | Result |
|---|---:|---|
| Keep $H$ and three source summands, complete with two arbitrary positive rational bases | 31,815 | Every completion excluded |
| Keep four summands in any rational scale, release the right-hand side and the fifth base entirely | 31,815 | Every completion excluded |
| Keep $H$ and two summands, use the half-sum or half-difference of two discarded bases as a third new base, solve for the two others over the rationals | 381,780 choices | 26 restore an original summand, all 381,754 other positions excluded |
| Keep three summands from one source and take the new right-hand base and two new summands from an independently chosen source's pool, in any common rational scale | 38,774,857 positive donor triples versus 31,815 recipient triples | No exact match |

In every primitive seven-summand identity with $7\mid H$, all seven input bases are 7-adic units. The mod-7 count must be seven or zero, and zero contradicts primitivity. In a five-summand solution with right-hand base $H$, the five rational summands must all be 7-integral. A negative minimum valuation would leave a sum of one through five nonzero sixth powers equal to zero modulo 7. Since $7\mid H$, they must then all be divisible by 7. Thus no such seven-term identity can supply even one original summand while keeping its target, including after a common rational rescaling.

## Two free rational summands

Let $N$ be the positive sixth-power-free representative of a residual. The equation becomes $u^6+v^6=Nw^6$ with $\gcd(u,v)=1$ in a primitive triple. The plane sextic has genus ten. At odd primes congruent to 1 modulo 4 there is a smooth point at infinity and nearby affine local points. At primes $p\equiv3\bmod4$, cancellation of two unit sixth powers is impossible. Thus $v_p(N)$ must be zero. At 3 the unit must be 1 or 2 modulo 9. At 2 the possibilities are an odd unit congruent to 1 modulo 8 or valuation one with unit congruent to 1 modulo 4. The wild tests are also sufficient by the local sixth-power unit criterion. For the remaining inert primes through 400, enumerate sums of two residues and lift through a nonzero derivative. At higher primes of good reduction the genus-ten Hasse–Weil bound is positive.

For four old summands replaced by two, 208 residuals pass all local tests. Gaussian factorization of $u^3+iv^3$ and local tests on the resulting real and imaginary cubes eliminate 177. Splitting $u^6+v^6=(u^2+v^2)(u^4-u^2v^2+v^4)$ eliminates the final 31. The factors are coprime because a common prime would divide 3, which never divides a primitive sum of two squares. If the second factor were square, the point $(r^2,rz)$ with $r=u/v$ and $z^2=r^4-r^2+1$ on $Y^2=X^3-X^2+X$ forces $r=1$ or 0. The equal-input case has sixth-free class 2. None of the 208 classes is 2. [Exact rank and torsion](exceptions.txt) · [Descent certificates](descent.json)

For the half-sum and half-difference replacements, put $L=\sum_{i=1}^5 b_i^6$ over the five discarded entries. Test $64L-(b_j\pm b_k)^6$ up to sixth-power scale. There are 381,748 distinct normalized raw residuals among the 381,754 nontrivial choices. Exactly 474 are everywhere locally soluble. The Gaussian test removes 419, the coprime rational-factor test removes 53, and joined Gaussian/Eisenstein tests remove the final two. Their source right-hand bases are 552,521 and 1,023,839. The joined tests use the shapes $u+iv=\epsilon\alpha z^6$ in the Gaussian integers and $u^2+\omega v^2=\beta t^6$ in the Eisenstein integers. Local tests impose the other factor's sixth-power class or the two square coordinates respectively. [Global cases](middle-certs.jsonl) · [Descent formulas and local charts](../r13-free-pair/README.md)

## Releasing the right-hand base

For a primitive quartet $(a,b,c,d)$ let $K=a^6+b^6+c^6+d^6$. A completion in any rational common scale is equivalent to finding positive $F>E$ with $F^6-E^6=K$. Write $F/E=f/e$ in lowest terms. Then
$$
(f-e)(f+e)(f^2+fe+e^2)(f^2-fe+e^2)=K\cdot(\text{rational sixth power}).
$$
At each prime greater than 3 at most one factor is divisible by the prime, and primes congruent to 2 modulo 3 cannot divide either quadratic factor. At 2 and 3 the allowed overlaps are enumerated separately. For the globally chosen sixth-power-free coefficients of the four factors, compare the four local shapes simultaneously using the [44 checked residue tables](../cyclotomic/export_tables.py). The implementation uses arbitrary-precision integers and proves all input factors prime using PARI.

The 98,005,014 coefficient allocations give 64,210 survivors of the finite tests. In every surviving allocation $3AB$ is a square, where $A,B$ are the coefficients of the two quadratic factors. Then $z^2=3(r^4+r^2+1)$ for $r=f/e$, and $(3r^2,3rz)$ is on $Y^2=X^3+3X^2+9X$. This curve has rank zero and its finite points have abscissas 0 and 3. Hence $r>1$ is impossible. Six known nontrivial differences of sixth powers survive the same tests with the expected allocation. [Exact elliptic computation](exceptions.gp) · [Sieve output](released.txt)

## Searching for new positive values

For each seven-term identity, form a pool from its eight bases and all pairwise half-sums and absolute half-differences. Clear the common denominator 2. Choose a target $F$ and summands $U,V$ in this pool, allowing $U=V$. Test every positive $R=F^6-U^6-V^6$. For any three retained summands from any independently chosen identity, with primitive sixth-power sum $K$, a completion occurs exactly when $R/K$ is a rational sixth power. Compare valuations modulo 6 and residue-unit sixth-power classes at nine primes. For every surviving pair remove $\gcd(R,K)$ and take exact integer sixth roots of both reduced entries. There were 99,619 candidates for the last test and no match. Each of the 909 pools also passed a planted sixth-power comparison of reduced rational scale $2/7$. [Exact search](cross.cpp) · [Counts](cross-complete.txt)

## Reproduction

Requires Python 3 with SymPy, PARI/GP, C++17 and GMP. The scripts use the sibling r13-free-pair and shape-64 directories. The published source CSV is fetched into a temporary location. The derived factor and sieve chunks are regenerated locally.

~~~sh
python sources.py /tmp/r14-seven.csv
python classify.py /tmp/r14-seven.csv
python descend.py
python middle.py /tmp/r14-seven.csv
python factor_reverse.py /tmp/r14-seven.csv
g++ -O3 -std=c++17 released.cpp -lgmpxx -lgmp -o /tmp/r14-released
python run_released.py
gp -fq exceptions.gp
python audit.py /tmp/r14-seven.csv
python cross_inputs.py /tmp/r14-seven.csv
g++ -O3 -std=c++17 cross.cpp -lgmpxx -lgmp -o /tmp/r14-cross
/tmp/r14-cross /tmp/r14-cross.in
~~~

The audit independently reconstructs both kinds of residual from the CSV, checks every Gaussian local chart and conjugate allocation in the 682 lists, and compares the released-target sieve's complete set of quartets to the source. The positive controls for the two-free-summand descent are $1^6+3^6$, $2^6+3^6$ and $3^6+4^6$. [Audit output](audit.txt)
