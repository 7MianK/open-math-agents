# The cubic slice with fixed bases 2, 9, 16 cannot give a rational witness

There are no positive rational $F,U,E$ satisfying both
$$F^3-U^3=4833,\qquad E^6=9666U^3+6049168.$$
The conclusion covers arbitrary rational denominators.

**The denominator is a square divisible by 9.** Write $F/3=B/C$ and $U/3=A/C$ with positive integers in primitive projective coordinates. Then
$$B^3-A^3=179 C^3,\qquad E^6=2\cdot 3^6\cdot179\,(A/C)^3+6049168.$$
The three integers $A,B,C$ are pairwise coprime: a prime common to $A,B$ forces $p^3\mid179C^3$, hence $p\mid C$, and a common divisor of $A,C$ or $B,C$ immediately divides the remaining one. Write $v_p$ for the additive prime valuation. At $p=2,179$, a denominator exponent $k=v_p(C)>0$ gives $v_p(E^6)=1-3k<0$, impossible modulo 3. At any other $p\ne3$ dividing $C$, it gives $v_p(E^6)=-3k$, so $k$ is even.

At $p=3$, $6049168\equiv7\pmod9$. If $v_3(C)\le1$, the correction has valuation at least 3, and $E$ would be a 3-adic unit with sixth power 7 modulo 9. Every 3-adic unit has sixth power 1 modulo 9. If $v_3(C)>2$, the first term dominates and $v_3(E^6)=6-3v_3(C)$ again forces an even exponent. Thus $C$ is an odd square with positive even 3-adic valuation.

**Split the difference of cubes.** Let $H=B-A$ and $N=B^2+AB+A^2$. Their gcd divides 3: a common prime must divide $3A^2$ and $\gcd(H,A)=1$, and $v_3(N)=1$ whenever $3\mid H$ (expand $N=3A^2+3AH+H^2$). We have $3\mid H$ since $3\mid C$. The prime 179 divides $H$ because cubing modulo 179 is injective, and it cannot divide $N$. From $HN=179 C^3$ we obtain
$$H=179\cdot 3^2s^3,\qquad N=3z^3,\qquad C=3sz.$$
Here $3\nmid z$, and $s,z$ are coprime. As $C$ is a square, $z=w^2$ and $s=3t^2$ for positive integers $w,t$. Hence $H=179\cdot3^5t^6$ and $N=3w^6$, with $w$ odd and prime to 3.

**Contradiction modulo 9.** The identity $4N=3(A+B)^2+H^2$ yields
$$(2w^3-A-B)(2w^3+A+B)=3^9\cdot179^2 t^{12}.$$
Both factors are positive. They are odd since the equation $B^3-A^3=179 C^3$ with $C$ odd makes $B,A$ opposite in parity. Any odd prime dividing both divides $w$ and $A+B$; reducing $N=B^2+AB+A^2$ then forces it to divide both $A$ and $B$, contrary to coprimality. The two factors are thus coprime. Precisely one is divisible by 3. The other is a positive twelfth power, possibly multiplied by $179^2$, and is a 3-adic unit. This other factor is 1 modulo 9 because $179^2\equiv1\pmod9$ and every unit twelfth power is 1 modulo 9. The factor divisible by 3 is divisible by $3^9$. Their sum is therefore 1 modulo 9. But their sum is $4w^3$, which is 4 or 5 modulo 9. This contradiction excludes the proposed slice.

The proof does not require a Mordell–Weil basis or rank computation. The finite residue verifier may be run as `python3 certificate.py`; the earlier broader projective enumerator is `test.py`.

The same proof applies to $F^3-U^3=S$ and $E^6=2S U^3+L$ whenever $S=3^{3s}p$ with $s\ge1$, $p$ an odd prime congruent to $-1$ modulo 9, and $L$ an integer whose residue modulo 9 is neither 0 nor 1. Indeed scale $F,U$ by $3^s$ to get $B^3-A^3=pC^3$ and coefficient $2\cdot3^{6s}p$ in the second equation. If $v_3(C)<2s$ the correction vanishes modulo 9; if $v_3(C)>2s$ its negative valuation $6s-3v_3(C)$ must be a multiple of six. Thus every allowable denominator still has positive even 3-adic valuation, and the proof uses only that cubing modulo $p$ is bijective and $p^2\equiv1\pmod9$. This is a sufficient criterion; no necessity is asserted.
