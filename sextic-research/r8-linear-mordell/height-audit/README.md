# Certified height bound on the square quartic factor

Let \(F=A+B\) with positive coprime \(A,B\), \(A\ne B\), and put
\[
Q=6(A^4+B^4)+15AB(A^2+B^2)+20A^2B^2.
\]
Suppose \(Q/6=w^2\) in \(\mathbf Q\). For the elliptic multiplier \(n\) defined below, the implication independently proved here is
\[
|n|\ge456191\quad\Longrightarrow\quad F>10^{56,701,907,954}.
\]
The lower bound on \(|n|\) is an input from the separate congruence argument. The steps here also prove the Mordell–Weil generator claim using elementary local calculations and a finite height check. [Pure Python verifier](verify.py) · [Exact verification output](verification.json)

## Coordinates and rational group

Put \(s=(A-B)/F\). Expansion gives \(8Q/F^4=s^4+16s^2+31=48(w/F^2)^2\). Consequently
\[
 R=(3s^2,36sw/F^2)\in E(\mathbf Q),\qquad E:y^2=x^3+48x^2+279x.
\]
The change \((X,Y)=(x+16,y)\) gives \(Y^2=X^3-489X+3728\). It sends \(P=(3,36)\) and \(T=(0,0)\) to \((19,36)\) and \((16,0)\), respectively, matching the generator and torsion coordinates of Cremona 98208j1.

Here is an independent rank calculation. Use standard rational two-isogeny descent for \(y^2=x^3+ax^2+bx\) and its partner with \(a'=-2a, b'=a^2-4b\). The map \(\alpha\) sends ordinary points to the squareclass of \(x\), sends the identity to 1, and sends \((0,0)\) to \(b\). The possible squarefree representatives \(d\) have prime support dividing \(b\). They require a primitive integer solution of
\[
 W^2=dU^4+aU^2V^2+(b/d)V^4.
\]
This follows by writing \(x=d(U/V)^2\); the resulting square root of an integer is integral. On \(E\) the four positive classes \(1,3,31,93\) occur using \(P,T\). The negative classes \(-1,-3,-31,-93\) have no primitive quartic solutions respectively modulo 27, 9, 27, 9. On the partner \((a',b')=(-96,1188)\), all negative classes are excluded over the reals. The positive classes 2, 3, 6, 11, 22, 66 are impossible respectively modulo 32, 16, 16, 16, 16, 32. The remaining 1 and 33 occur at the identity and the rational point of order two. For each modular check one of \(U,V\) is a unit at the chosen prime, and the script tests both unit charts. The two-isogeny formula \(2^{\operatorname{rank}E}=|\alpha(E)||\alpha(E')|/4\) therefore yields rank one. In terms of isogeny indices, \([E:2E]=4\cdot2/2=4\) because the dual isogeny's kernel class 33 is nontrivial, and \(E(\mathbf Q)[2]\) has order two since 1188 is nonsquare. The argument below certifies that \(P\) generates the free part and that \(T\) is all the nontrivial torsion.

## Uniform height constants

Use \(H=\max(|X|,Z)\) for a reduced affine coordinate \(x=X/Z\), \(Z>0\), and \(h=\log_2 H\). Its duplication homogeneous coordinates are
\[
f_1=(X^2-279Z^2)^2,\qquad g_1=4XZ(X^2+48XZ+279Z^2).
\]
They satisfy \(\max(|f_1|,|g_1|)<2^{17}H^4\). To bound cancellation, set \(f(t)=(t^2-279)^2\), \(g(t)=4t(t^2+48t+279)\). Direct polynomial multiplication gives
\[
-4(t^2+32t-396)f(t)+(t^3-16t^2-465t+8928)g(t)=123300144<2^{27}.
\]
Any common divisor of \(f_1,g_1\) is coprime to \(Z\) since \(f_1\equiv X^4\bmod p\) at each \(p\mid Z\). Substitution of \(t=X/Z\) modulo that divisor proves it divides 123300144.

For \(|x|\le1\), the raw numerator is at least \(H^4\). For \(1\le x\le32\), the raw denominator divided by \(H^4\) is at least \(4/x\ge1/8\). For \(|x|\ge32\), the raw numerator divided by \(H^4\) is at least \((1-279/1024)^2>1/2\). These cases show \(4h-30\le h(2R)\le4h+17\) on the positive component. All the successive doubles of \(P\) stay positive by the duplication formula.

A slightly weaker lower bound works for every rational point. Only \(-32\le x\le-1\) needs an additional check. Put \(r=|x|\). For \(|r^2-279|\ge r^2/4\), the numerator is at least \(H^4/16\). Otherwise \(14<r<20\), and \(48r-r^2-279\ge197\) by monotonicity on that interval. Thus the absolute denominator divided by \(H^4\) is at least \(4\cdot197/20^3>1/16\). It follows that \(4h-31\le h(2R)\) everywhere. At the identity use normalized coordinates \((1,0)\), so \(h=0\); the polynomial formula is also valid at the point of order two.

Use \(\mu(R)=\lim_{k\to\infty}4^{-k}h(2^kR)\), twice the ordinary Néron–Tate height expressed in base 2. The standard quadratic height theorem gives \(\mu(nR)=n^2\mu(R)\) and invariance under torsion translation (Silverman, *The Arithmetic of Elliptic Curves*, Chapter VIII, §9). Telescoping the elementary doubling bounds yields
\[
 h(R)-31/3\le\mu(R)\le h(R)+17/3.
\]
On the positive doubling orbit the lower error is \(30/3\). Exact duplication from \(P\) gives 8, 26, 119 and 476 bits in \(H(2P),H(4P),H(8P),H(16P)\). In particular
\[
 465/256\le\mu(P)<(476+17/3)/256.
\]

## Saturation and final exponent

Every torsion point has \(h\le31/3<11\). If \(P=mD+T_0\) for \(|m|\ge2\) and torsion \(T_0\), then \(h(D)\le\mu(P)/4+31/3<11\) also. Any finite point with \(h<11\) has \(H\le2047\). For the integral Weierstrass equation, negative \(v_p(x)\) gives \(2v_p(y)=3v_p(x)\), so the denominator of \(x\) is a square. The finite search takes \(x=u/v^2\), \(v^2\le2047\), \(|u|\le2047\), \(\gcd(u,v)=1\), and tests whether \(u(u^2+48uv^2+279v^4)\) is an integer square. It returns only
\[
 0,\quad 3,\quad 93,\quad 225/16,\quad 496/25.
\]
These are the coordinates of \(T,P,P+T,2P,2P+T\), since addition by \(T\) sends \(x\ne0\) to \(279/x\). The strictly positive lower height of \(P\) makes every point on that list except \(T\) nontorsion. A generator of a hypothetical proper free supergroup of \(\langle P\rangle\) would belong to the same list, which is impossible. It follows that \(E(\mathbf Q)=\langle P\rangle\oplus\langle T\rangle\).

The squareclass of \(x(R)=3s^2\) is 3, whereas \(\alpha(P)=3\) and \(\alpha(T)=31\). Thus \(R=nP\) with odd \(n\), without a torsion translation. From \(|A-B|<F\) we have \(H(x(R))\le3F^2\), regardless of any cancellation in the displayed coordinate. Combining these inequalities gives
\[
 \log_2 F>\tfrac12\bigl(465 n^2/256-17/3-2\bigr).
\]
At \(|n|=456191\), the right-hand side is the exact fraction \(290313768725107/1536\). Since \(2^{10}>10^3\), the corresponding strict lower bound on \(\log_{10}F\) is \(290313768725107/5120=56,701,907,954+627/5120\). The inequalities grow with \(|n|\).
