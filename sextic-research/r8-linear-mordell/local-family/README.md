# Everywhere locally soluble positive splits with a square quartic factor

There are infinitely many coprime positive integer pairs $A,B$, with $F=A+B$ arbitrarily large, for which
$$
 Q/6=\bigl(6(A^4+B^4)+15AB(A^2+B^2)+20A^2B^2\bigr)/6
$$
is an integer square and $F^6-A^6-B^6$ is a sum of three nonzero sixth powers over every completion of $\mathbb Q$. The following construction also gives a concrete positive split by its elliptic multiplier. Global representability by three rational sixth powers remains open for these splits.

Use $E:Y^2=X^3+48X^2+279X$ and $P=(3,36)$. Define $n=n_0+j\,T$ by
~~~
n0 = 38776457838188931630310535915633825936656297634649354842167981469447216641
T  = 41164047254956972722639265474696646304664903575647341627438528356506234880
~~~
All these multipliers meet the finite local conditions. Retain the real subfamily with $0<X(nP)<3$. It is infinite and already includes $j=1$, where outward-rounded arithmetic proves
$$0.761784178173\ \le X(nP)\le\ 0.761784178174.$$
The multiplier for that member is
~~~
79940505093145904352949801390330472241321201210296696469606509825953451521
~~~
[Certified real interval](real.txt) · [Exact integer interval verifier](real_interval.py)

## From multipliers to splits

On $E$ the usual 2-isogeny descent homomorphism takes an ordinary point to the square class of its $X$-coordinate; it sends the identity to 1 and $(0,0)$ to 279. The chord identity behind the homomorphism is that the three intersections with a line $Y=mX+c$ have abscissas whose product is $c^2$. The point $P$ is nontorsion: $X(2P)=225/16$, so the integral short model obtained by $X\mapsto X+16$ has a nonintegral torsion abscissa if $P$ is torsion, contrary to Nagell–Lutz.

Every multiplier in the given progression is odd. Therefore $X(nP)=3s^2$ with $s\in\mathbb Q^\times$. For $0<X<3$ take $0<s<1$. Use rational split entries $(1+s)/2$ and $(1-s)/2$, then scale them to coprime integers $A,B$ with sum $F$. The elliptic equation gives
$$
 s^4+16s^2+31=48\left(\frac{Y(nP)}{36s}\right)^2=\frac{8Q}{F^4}.
$$
Consequently $Q/6$ is a rational square. Its reduced denominator divides 6 and is a square, hence is 1. Direct expansion gives the normalized residual
$$
 L(nP)=\frac{F^6-A^6-B^6}{F^6}
      =\frac{(3-X(nP))(X(nP)^2+48X(nP)+279)}{864}.
$$

## A simple zero near the identity translate

At the point at infinity use the standard formal parameter $z=-X/Y$. The formal group and its normalized invariant differential are defined over $\mathbb Z_p$ for this integral model, including at primes of bad reduction. For our integral affine point $P=(3,36)$ the addition law gives
$$X(P+V)=3+72z(V)+O(z(V)^2)$$
with integral higher coefficients. Here is one direct check: $X(V)=z^{-2}-48+O(z^2)$, and $w=-1/Y(V)=z^3+O(z^5)$. The slope of $P,V$ is $-(1+36w)/(z-3w)$, which is $-z^{-1}-3z-36z^2+O(z^3)$; its square minus $48+3+X(V)$ gives the asserted expansion. All denominators after removing the indicated powers of $z$ are power series with constant coefficient 1. In particular,
$$864 L(P+V)=-31104\,z(V)+z(V)^2\mathbb Z_p[[z(V)]].$$
If $v_p(z(V))\ge v_p(31104)+k$, the unit part of $L(P+V)$ modulo $p^k$ is exactly that of $-36 z(V)$, and the two valuations agree.

For a formal point $U$ with $v_p(z(U))=a$, write $z(U)=p^a u$. The formal logarithm is $z+\sum_{i\ge2}b_i z^i/i$ with $b_i\in\mathbb Z_p$. At each anchor depth in the table below, $(i-1)a-v_p(i)\ge k$ for every $i\ge2$. Thus its ratio to $z$ is 1 modulo $p^k$ on that full depth neighborhood. Multiples of $U$ remain in the neighborhood, and the logarithm multiplies by the ordinary integer multiplier. For each nonzero integer $\ell$ this proves
$$
 v_p(z(\ell U))=a+v_p(\ell),\qquad
 \operatorname{unit}_p(z(\ell U))\equiv u\operatorname{unit}_p(\ell)\pmod{p^k},
$$
where $\operatorname{unit}_p(x)=x/p^{v_p(x)}$. This argument supplies the uniform congruences for the whole progression.

## Local anchors and the Chinese remainder theorem

Set $M=\operatorname{lcm}(8,108,10,32,40,84,156,54)=393120$ and put $n=1+Mr$. For each prime the anchor is $U=mP$; $a=v_p(z(U))$ and $u$ is its unit modulo $p^k$. An exact calculation also gives $v_p(X(U))=-2a$, as required for a formal point. Write $b=a+v_p(M/m)$. The conditions on $r$ are $r\equiv c\,p^h\bmod p^{h+k}$.

| $p$ | $m$ | $a$ | $u$ | $k$ | $b$ | $h$ | $c$ | $v_p(L)$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 8 | 4 | 1 | 3 | 6 | 4 | 3 | 12 |
| 3 | 108 | 3 | 1 | 2 | 3 | 7 | 5 | 12 |
| 7 | 10 | 2 | 2 | 1 | 3 | 3 | 5 | 6 |
| 31 | 32 | 1 | 10 | 1 | 1 | 5 | 29 | 6 |
| 67 | 40 | 1 | 51 | 1 | 1 | 5 | 13 | 6 |
| 79 | 84 | 1 | 20 | 1 | 1 | 5 | 6 | 6 |
| 139 | 156 | 1 | 34 | 1 | 1 | 5 | 137 | 6 |
| 223 | 54 | 1 | 152 | 1 | 1 | 5 | 45 | 6 |

For $V=MrP$, apply the logarithm calculation with $\ell=(M/m)r$. One obtains $v_p(z(V))=b+h$ and the unit part $u\operatorname{unit}_p(M/m)c$. The table guarantees $b+h\ge v_p(31104)+k$ and sets
$$c\equiv[-\operatorname{unit}_p(36)\,u\,\operatorname{unit}_p(M/m)]^{-1}\pmod{p^k}.$$
It follows that $v_p(L)=v_p(36)+b+h$ is the last column, and its unit is 1 modulo $p^k$ at every prime. Intersecting the eight pairwise coprime conditions on $r$ gives the displayed $n_0,T$. Increasing every target valuation by any fixed multiple $6d$, $d\ge0$, just increases every $h$ by $6d$ and gives another progression. [CRT code](progression.py) · [Exact residues, moduli, and progression](certificate.json)

The [rational verifier](small_points.py) computes each small multiple from the chord law using exact fractions. [PARI input](verify.gp) also computes each anchor exactly and directly evaluates $n_0-T,n_0,n_0+T,n_0+2T$ at all eight primes at high precision, by both ordinary multiplication and grouping through $mP$. [Recorded checks](verified.txt)

## All completions and unbounded height

At the eight displayed primes, the valuation of $L$ is divisible by 6 and its unit is a sixth power. The sufficient unit neighborhoods used here are $1+8\mathbb Z_2$, $1+9\mathbb Z_3$ and $1+p\mathbb Z_p$ for $p>3$. Thus $L$ itself is a nonzero local sixth power. It is also a sum of three nonzero local sixth powers: subtract two sufficiently small nonzero sixth powers and the remainder stays in the same sixth-power class.

At every other prime the projective Fermat sextic $x^6+y^6+z^6=0$ has a nonsingular point modulo $p$. For $3<p\le400$, [direct enumeration](small_points.py) confirms that the six odd exceptions displayed after 2 and 3 are the only exceptions. For $p>400$ the smooth plane curve has genus 10; Hasse–Weil gives at least $p+1-20\sqrt p>0$ points. To represent an arbitrary nonzero $p$-adic scalar, multiply it by a sixth power of $p$ until it is divisible by $p$, then lift a primitive Fermat zero by Hensel and rescale. Coordinates that reduce to zero can be selected nonzero by a sufficiently small perturbation. At the real place $0<X<3$ gives $L>0$, which is a sum of three positive real sixth powers. Multiplication by $F^6$ gives the statements for the original integral residual.

Finally $P$ lies on the real identity component, since its abscissa is positive and the three real roots of $X(X^2+48X+279)$ have largest root 0. This component is a circle. The non-torsion point $TP$ generates a dense subgroup, so its forward orbit translated by $n_0P$ visits $0<X<3$ infinitely often. Each abscissa occurs at most twice among distinct multiples, and a bounded integral $F$ permits only finitely many primitive splits. The resulting $F$ are unbounded. This proof does not require an estimate for the canonical height or a claim that $P$ generates the full rational Mordell–Weil group.

~~~sh
python3 progression.py > /tmp/local-split-crt.json
cmp /tmp/local-split-crt.json certificate.json
python3 small_points.py
python3 real_interval.py
gp -fq -s 256M verify.gp
~~~
