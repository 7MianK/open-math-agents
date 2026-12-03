# A 3-adic obstruction to every signed-seed chord and tangent

Let $0<s<1$ be a sum of two rational sixth powers. On the smooth plane cubic
$$\mathcal C_s\colon U^3+sW^3=(1-s)T^3$$
start at $P=(1:-1:1)$. No point obtained by any finite sequence of rational tangents and chords from $P$ can be written $(u^2:w^2:t^2)$ with nonzero rational $u,w,t$. The statement allows all denominators and all numbers of chord operations. A putative positive solution in this family must give a rational point outside the set generated from $P$.

## Which coefficient is small

For $s=a^6+b^6$, every $3$-adic unit sixth power equals 1 modulo 9. Factoring the smaller of the two valuations shows $v_3(s)\in6\mathbf Z$ and the residual unit is 1 or 2 modulo 9. The three signed coefficients after the coordinate change $(U,W,T)\mapsto(U,-W,T)$ are $(1,-s,s-1)$. They sum to zero. The marked point now has three coordinates 1.

If $v_3(s)>0$, then $s$ has valuation at least 6 and the other two coefficients are units. If $v_3(s)<0$, multiply all coefficients by $1/s$; exactly one now has valuation at least 6 and the other two are units. Suppose $s$ is a unit. If $s\equiv2\bmod9$, the candidate sixth-power equation reads $u^6+2w^6+t^6\equiv0\bmod9$. Clearing a common local scale, at least one coordinate is a unit, and the left side is 1, 2, 3 or 4 modulo 9. Thus there is no local point. If $s\equiv1\bmod9$ then
$$v_3(u^6+s w^6)=6\min(v_3(u),v_3(w)),$$
since the two leading unit terms cannot cancel modulo 3. A local sixth-power representation therefore requires $v_3(1-s)\in6\mathbf Z$. This is a positive multiple of 6 because $s\equiv1\bmod9$.

Consequently, in every case still capable of a lift, reorder the signed coordinates to place the small coefficient on $Z$ and divide by a unit to obtain
$$X^3=(1-\epsilon)Y^3+\epsilon Z^3,\qquad e=v_3(\epsilon)\ge6.$$
The marked point is $(1:1:1)$. This permutation is just a bookkeeping step; the minus sign on the original $W$ will be restored at the end.

## A residue disk closed under the construction

Write $\epsilon=3^e\omega$, with $\omega\in\mathbf Z_3^\times$. The invertible linear change $X=Y+3^{e-1}D$ over $\mathbf Q_3$ yields the integral cubic
$$D Y^2+3^{e-1}D^2Y+3^{2e-3}D^3=\omega(Z^3-Y^3).$$
Its reduction modulo 3 is $D Y^2=\bar\omega(Z-Y)^3$. The marked point is $(D:Y:Z)=(0:1:1)$, a smooth point. Consider all $3$-adic points with this same projective reduction; each has a unique representative with $Y=1$.

For two distinct such points put $A=3^{e-1},B=3^{2e-3}$. Subtracting the two affine equations gives
$$
(D_1-D_2)[1+A(D_1+D_2)+B(D_1^2+D_1D_2+D_2^2)]
=\omega(Z_1-Z_2)(Z_1^2+Z_1Z_2+Z_2^2).
$$
The bracket on the left is a unit and the last factor on the right vanishes modulo 3. Distinct points therefore have distinct $Z$ and their chord has slope $(D_1-D_2)/(Z_1-Z_2)\in3\mathbf Z_3$. A tangent has the same property by differentiation, since its slope is $3\omega Z^2/(1+2AD+3BD^2)$. The intercept also vanishes modulo 3 because $D\equiv0$. Every one of these lines reduces to $D=0$.

On the special cubic, $D=0$ forces $Z=Y$, so the line has the unique projective point $(0:1:1)$ on that cubic. The third intersection on the generic fibre reduces to it as well: normalize its three coordinates to be integral and primitive, then reduce the integral line and cubic equations. This proves that the residue disk is closed under every chord and tangent. After undoing the linear changes, every point so obtained has original reduction $(U:W:T)=(1:-1:1)$. The ratio $W/U$ is a unit congruent to $-1$ modulo 3, so it cannot be a rational square.

The proof uses only local arithmetic. In fact the residue-disk argument works whenever $e\ge2$, and applies to any initial set of rational points in that disk. Independent rational points in other residue disks are outside the scope of the obstruction.
