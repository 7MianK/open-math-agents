# Gaussian descent on the two remaining coefficients

Run `python3 verify.py` in this directory. The verifier uses Python's standard library. It checks recursive prime certificates, the four roots over each finite field, the resulting sixth-power character values, and the match to the two rows in [the preceding sieve](../ramified-result.json).

Suppose coprime integers $u,v$ satisfy both

    u² + v² = B z⁶,       u⁴ − u²v² + v⁴ = C w⁶,

for $B=1$ or $2$. Let δ be 0 or 1, respectively. Write $α=u+iv$ in the Gaussian integers. Any common Gaussian prime factor of α and its conjugate divides both $2u$ and $2iv$. Since $u,v$ are coprime, this prime can only be associated to $1+i$. For opposite parity the norm is odd. For two odd bases the norm is 2 modulo 4 and α contains exactly one factor $1+i$. Hence the exponent of 2 in $u²+v²$ equals δ and $z$ is odd in both cases.

After removing $(1+i)^δ$, the resulting Gaussian integer is coprime to its conjugate and has norm $z^6$. Unique factorization in the Gaussian integers gives

    u + iv = ε (1 + i)^δ γ⁶

with ε a Gaussian unit. The quotient ε/conjugate(ε) is ±1.

Take a certified prime divisor $p$ of $C$ with $p$ congruent to 1 modulo 12, and fix $I²=-1$ modulo $p$. Coprimality and the quartic equation imply that both $u$ and $v$ are units modulo $p$. The element $s=u/v$ satisfies $s⁴-s²+1=0$. It cannot equal $I$ or $-I$ since substitution gives 3. Thus both images of α and its conjugate are nonzero under reduction $i↦I$. Passing to the quotient of the Gaussian power equation and its conjugate gives

    (s + I) / ((s − I) I^δ) = ± (γ / conjugate(γ))⁶    modulo p,

because $(1+I)/(1-I)=I$. The sign disappears in the sixth-power test since $(p-1)/6$ is even. Consequently the left side raised to $(p-1)/6$ must equal 1.

The [certificates](certificates.json) give one root $a$ of the quartic for each prime. The four distinct roots $a,-a,1/a,-1/a$ exhaust a degree-four polynomial over the prime field. For each row the verifier calculates the character at all four roots and obtains four values different from 1, contradicting the necessary condition. This rules out the two rows at every scale.

## A root-free test for the prime

The descent also proves that 3 is a cube modulo every prime $p>3$ dividing $C$ for either value of $B$. Choose the image of $i$ to be $I=s³$, which satisfies $I²=-1$ since $(s²+1)(s⁴-s²+1)=s⁶+1=0$. Write $t=s²$. From $t²=t-1$ we have $(1-t)t=1$. Therefore

    (s+I)/(s−I) = (1+t)/(1−t) = t(1+t) = 2t−1,
    (2t−1)² = −3.

Squaring the Gaussian quotient now gives $-3=(-1)^δ h^{12}$ for a nonzero residue $h$. Both signs are cubes, so 3 must be a cube. The verifier independently computes the following cubic residue tests. Both contradict the necessary value 1.

| Prime divisor of $C$ | $3^{(p-1)/3}$ modulo $p$ |
| ---: | ---: |
| 2151771492814298437800505981738994544673 | 163808241365201448788311826974952371966 |
| 1657 | 1586 |
