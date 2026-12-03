# A rational cubic family seeking a five-term sextic identity

Fix $F=1,A=t^2,B=2t^2,n=1-65t^{12}$. The code explicitly constructs rational $X,Y,Z$ with $X^3+Y^3+Z^3=n$. A nonzero rational parameter for which all three are squares supplies the five bases $t^2,2t^2,\sqrt X,\sqrt Y,\sqrt Z$, after taking absolute values and clearing denominators. For every finite set of primes there are nonzero rational parameters making the coordinates positive real numbers and squares simultaneously at all the prescribed primes. The exact example for all 25 primes through 100 fails the three rational square tests. [Construction](arc.py) · [Exact results](arc.txt)

## The starting curve

Set $q=(3nh^3-1)/2$. The point $C_n(h)$ has coordinates $(q^3-3q^2+1,-q^3+3q^2+6q+2,3q(1+2q))/(3h(q+1)^2)$. The cubes of the three numerators sum to $9(q+1)^6(2q+1)$. This is Ryley's formula with the original parameter $d=nh$. [Published transcription](https://doi.org/10.1090/S0025-5718-07-01947-3) · [Comparison](homogeneous.py)

No individual Ryley point with three nonzero coordinates has all three square even over the 3-adics. The ratios of the first and second coordinates to the third are the two displayed cubic numerators divided by $3q(1+2q)$. For $v_3(q)<0$ the ratio of their leading units is $-1$ modulo 3. For integral $q$ outside $-1$ modulo 3 the two numerators are opposite nonzero residues. For $q=-1+3b$ the first numerator divided by 3 is $-1$ modulo 3, whereas $q(1+2q)=1$ modulo 3. These cases exhaust all nonzero coordinates. [Finite checks](ryley.py)

## The secant map

Write $L(v,w)$ for the third point of the chord, with the affine formula $(av-bw)/(a-b)$, where $a=\sum v_iw_i^2-n$, $b=\sum v_i^2w_i-n$. Define $G_n(h,k)=L(C_n(h),\operatorname{rev} C_n(k))$, with the first and last components interchanged by the reversal. Set $H=1,K=1/3,P(t)=(1,-t^4,-4t^4)$ and
$$
\Phi_n(h,k)=L(L(P(t),G_n(H,K)),G_n(h,k)).
$$
The chord involution gives $\Phi_n(H,K)=P(t)$. At $t=0$ the Jacobian determinant of the last two coordinates with respect to $h,k$ is $-85529925/212408$. In this chart take $h=1+(310988/366795)t^2$ and $k=1/3-(252343016/313609725)t^2$. Exact first derivatives give $X=1+O(t^2)$, $Y=t^2+O(t^4)$ and $Z=4t^2+O(t^4)$. The variation of $P$ starts at order four and that of $n$ at order twelve. Thus $X,Y/t^2,Z/(4t^2)$ all tend to 1. At every prime the squares contain a neighborhood of 1. Taking $t=M/(M^2+1)$ for growing powers of a multiple of the prescribed primes gives the real sign and all the local square conditions simultaneously. A separate exact control recovers the positive square triple $(1,4,9)$ on the cubic of coefficient 794.

## Rational parameters tested

At all good primes below 1,200, enumerate all finite parameter values directly in the chord formulas. Any intermediate pole and the projective parameter at infinity are retained. There are 189 restrictive primes. After sign symmetry the whole real positive region lies in $0<t<3/4$. For reduced $t=a/b$ the sieve excludes every parameter with $b\le100000$. The first prime alone leaves 388,028,622 pairs before the remaining tests. [Local tests](residues.py) · [Integer sieve](parameter_search.cpp) · [Run output](parameter-search.txt)

Run `python3 arc.py`, then `python3 residues.py`, compile `parameter_search.cpp` with a C++17 compiler, and run it with arguments `moduli.txt 100000`. [Genus, branch points and rational boundary](../r14-square-arc/README.md)
