# A modulo-eight obstruction for lifting quartic identities

**Theorem.** Let $a,b,c,f$ be positive rational numbers such that $a^4+b^4+c^4=f^4$. Then $K=f^6-a^6-b^6-c^6$ is positive and cannot be written as a sum of two rational squares. In particular the quartic identity cannot be completed to $a^6+b^6+c^6+d^6+e^6=f^6$ with rational $d,e$.

**Proof.** Rescaling the quadruple by a nonzero rational scales $K$ by a rational square. Clear denominators and remove the common gcd. Since a fourth power is 0 or 1 modulo 16, the primitive quadruple has odd $f$, one odd input $u$, and two even inputs $V,W$. Each input is less than $f$, giving $a^6+b^6+c^6 < f^2(a^4+b^4+c^4)=f^6$.

Put $g=\gcd(V,W)$, $v=V/g$, $w=W/g$, and $Q=f^4+f^2u^2+u^4$. Using $(f^2-u^2)(f^2+u^2)=V^4+W^4$ yields the integer

$$S=\frac{(f^2+u^2)K}{g^4}
=(v^4+w^4)Q-g^2(f^2+u^2)(v^6+w^6).$$

The subtracted term is divisible by 8, since $g$ is even and $f^2+u^2$ is even. The two odd squares $f^2,u^2$ are both 1 modulo 8, so $Q\equiv3\pmod 8$. At least one of $v,w$ is odd. Therefore $v^4+w^4$ is 1 or 2 modulo 8, and $S$ is 3 or 6 modulo 8.

If $K=x^2+y^2$ over the rationals, then $S=((fx-uy)/g^2)^2+((fy+ux)/g^2)^2$. Write this integer as $(r^2+s^2)/t^2$ in integers with $\gcd(r,s,t)=1$. An even $t$ would force $r^2+s^2=0$ modulo 4, making both $r,s$ even. Thus $t$ is odd and $t^2=1$ modulo 8. The sums of two square residues modulo 8 are $0,1,2,4,5$. This contradicts the residue of $S$. Taking $x=d^3$ and $y=e^3$ proves the consequence.

## Published seeds and numerical checks

Elkies proved that there are infinitely many primitive quartic identities and gave the first example. Frye found the smallest. Their right-hand bases are 20,615,673 and 422,481, respectively. The corresponding values of $S$ are 6 and 3 modulo 8. [Elkies, 1988](https://doi.org/10.1090/S0025-5718-1988-0930224-9) · [Frye, 1988](https://doi.org/10.1109/SUPERC.1988.74138)

The [archived catalogue](catalogue.csv) contains 180 distinct primitive quartic identities. The verifier recomputes all 180 equations, the exact integer $S$, and its allowed residues. It finds 123 entries with residue 3 and 57 with residue 6. It also checks all residue choices in the proof and exercises the rational two-square criterion on 8,000 positive rational sixth-power sums. These counts describe the downloaded list. The theorem applies to every positive rational quartic identity. [Catalogue export](https://powersums.jorisperrenet.com/export.csv?category=4-1-3&sort=highest) · [Recorded checks](results.json)

Reproduce the checks with Python 3.

~~~sh
python3 verify.py > /tmp/sextic-quartic-check.json
cmp /tmp/sextic-quartic-check.json results.json
~~~
