# A necessary Mordell–Weil rank for rational balanced triples

Suppose \(N\in\mathbf Q^\times\) and the equation
\[
 1+X^6+(1-X)^6=NW^6
\]
has a rational solution with \(W\ne0\). If some prime \(p\nmid66\) has odd \(v_p(N)\), then
\[
 \operatorname{rank} E_N(\mathbf Q)\ \ge 2,\qquad
 E_N:\ Y^2=X^3+15KX^2+15K^2X+33K^3,\quad K=32N.
\]
This criterion does not require a complete 2-descent or any particular 2-Selmer basis.

Write the three rational signed bases as \(s_1,s_2,s_3\) with \(\sum s_i=0\); scale them together so all three are \(p\)-integral and at least one is a unit. Then \(\sum s_i^6\) is nonzero and has odd valuation, since it is \(N\) times a sixth power. Thus \(\sum s_i^6=0\bmod p\). If some \(s_i=0\bmod p\), the sum is \(2t^6\bmod p\) for a unit \(t\). If two \(s_i\) agree modulo \(p\), it is \(66t^6\bmod p\). Both possibilities are excluded. Two opposite bases would give a zero third base. In particular the three \(s_i^2\) are distinct and nonzero modulo \(p\).

Set \(e_2=\sum_{i<j}s_i s_j\), \(e_3=s_1s_2s_3\). If \(e_2=0\bmod p\), the cubic of the signed bases gives \(s_i^3=e_3\bmod p\). Their sixth powers sum to \(3e_3^2\ne0\bmod p\). Consequently \(e_2\) is a unit. The three elements
\[
 u_i=(s_j-s_k)^2/s_i^2=-3-4e_2/s_i^2
\]
are distinct modulo \(p\). For \(f(u)=u^3+15u^2+15u+33\) one has \(s_i^6 f(u_i)=32\sum s_\ell^6\). Hence they are the three separate roots of \(f\bmod p\), each with a unique local lift \(\rho_i\in\mathbf Z_p\).

Each cyclic normalization gives a rational point \(P_i\) on \(E_N\) with abscissa \(K u_i\). The roots \(K\rho_j\) give local rational 2-torsion. For each \(j\), the squareclass character at an ordinary elliptic point is \([X-K\rho_j]\in\mathbf Q_p^\times/\mathbf Q_p^{\times2}\). It is a group homomorphism on \(E_N(\mathbf Q_p)/2E_N(\mathbf Q_p)\), by the usual Kummer map from the divisor \(2(K\rho_j,0)-2O\). The cubic \(f\) has no rational root, as direct testing of the signed divisors of 33 shows, so none of the three rational points has \(X=K\rho_j\).

For \(i\ne j\) the valuation of \(K(u_i-\rho_j)\) is \(v_p(K)\), which is odd. For the matching root the valuation is even because the three factors multiply to the square \(Y_i^2\). Under the three local characters followed by valuation parity, the points therefore have images
\[
 (0,1,1),\quad(1,0,1),\quad(1,1,0).
\]
They span dimension two over \(\mathbf F_2\). The rational Kummer quotient maps into this local character group; its own dimension is at least two. Since \(E_N(\mathbf Q)[2]=0\), that dimension is the Mordell–Weil rank. This proves the assertion.

A planted example has \(N=16418=2^6+3^6+5^6=2\cdot8209\); \(8209\) is a prime outside 66 and the three actual direct labels \(4,3,7\) span dimension two. [Three point computation](audit.json)

For a converse test on a known quotient point \((X,Y)\), take \(m=Y/(X-K)\) when \(X\ne K\). Intersect \(Y=m(X-K)\) with the elliptic curve and divide the resulting cubic by its known root. Substituting \(m^2=(X^3+15KX^2+15K^2X+33K^3)/(X-K)^2\), the remaining quadratic has discriminant
\[
 \frac{256K^3X(X+3K)^2}{(X-K)^4}.
\]
Away from \(X=-3K\) this is a rational square exactly when \(X/K\) is a rational square. A lift to the plane sextic further requires \(Y/K^2\) to be a rational cube. With \(c^2=X/K,\ z^3=Y/K^2\), the elliptic equation gives the plane sextic directly. A positive original triple additionally requires \(|c|<1\). The exceptional \(X=K\) corresponds to a zero signed base; \(X=-3K\) cannot come from a real ratio for \(K>0\).

In the archive's 28-source census, every direct elliptic curve has certified rank one. A short standalone check recomputes each residual from its two seed bases, proves its chosen odd-valuation witness prime, certifies the actual cubic class group and unit group, then recomputes the rank upper bound. Run `gp -fq -s 192M rank-28.gp`. In the separate free-seed census the same criterion excludes 324 of 340 candidates. The remaining eight rank bounds [0,2] and eight bounds [1,3] leave those rows open under this criterion alone. [Standalone GP verifier for 28](rank-28.gp) · [Output](rank-28.txt) · [All 368 rank computations](ranks.jsonl)
