# A bounded-height exclusion for a balanced triple in the five-summand sextic

Suppose positive rational numbers satisfy
$$F^6=A^6+B^6+u^6+v^6+(u+v)^6.$$
Normalize the scale so that $F,A,B$ are jointly coprime positive integers. The certificates below exclude every such solution with $F\le 400{,}000$. The relative scale and denominators of $u,v$ are unrestricted. Among the 12,539,604 primitive triples considered after the first divisibility tests, 12,539,505 have $A+B\ne F$. Consequently an integer solution with an additive triple among its summands would satisfy $F/\gcd(F,A,B)>400{,}000$, where $A,B$ are the two complementary bases.

| Stage | Primitive target triples remaining |
|---|---:|
| Congruences at 2, 3 and 7, positivity, and joint primitivity | 12,539,604 |
| Small-prime projective tests | 7,427 |
| Prime-factor splitting and lifting for the balanced sextic | 340 |
| Cubic classes in the quadratic field of discriminant $-132$ | 9 |
| Two elliptic 2-Selmer computations and the three-point line identity | 0 |

## Constructive test and reduction to integral residuals

Write $(u,v)=\lambda(x,y)$, with rational $\lambda>0$ and coprime integers $0<x\le y$. Set $H=x^6+y^6+(x+y)^6$. The necessary and sufficient success test is that $(F^6-A^6-B^6)/H$ be a positive rational sixth power. Its positive sixth root gives $\lambda$, including its denominator.

For primitive $x,y$, we have $v_2(H)=1$, $v_3(H)=0$ or 1, and $v_7(H)=0$. This follows by counting the two odd bases modulo 4 and the two or three units modulo 9 and 7. Hence $\lambda$ is integral locally at these primes. Modulo 8, 9 and 7 respectively, all unit sixth powers equal 1. If $F$ were divisible by one of those primes, the local count of unit bases on the right would be zero, forcing that prime to divide $F,A,B$. Thus $F$ is a unit and exactly one right-hand base is a unit at each prime. The unscaled balanced triple always has at least two units, so $v_p(\lambda)\ge1$ for $p=2,3,7$. Put
$$R=(F^6-A^6-B^6)/42^6>0,\qquad R=Nc^6,$$
where $N$ is sixth-power-free. Now $H=Nt^6$ for a positive integer $t$, since $H$ is integral and $N$ has prime exponents below 6. Conversely a point gives $\lambda=42c/t$.

Designate $A$ as the unique unit at 7, making the labeling unique. At each of 2 and 3, choose which of $A,B$ is a unit. Its ratio to $F$ is a sixth root of 1 modulo $p^6$. The other base is 0 modulo $p$. These four CRT branches enumerate the first row in the table. The small-prime tests compare the valuation modulo 6 and the unit component modulo 8, 9, or $p$ with those of $H$ up to a sixth power. For $p>3$, if any projective zero exists, the implementation skips that prime. Every primitive local pair occurs in a projective chart up to unit scaling.

A separate implementation buckets $A$ by $A^6\bmod 7^6$ and the multiples $B$ of 7 by $B^6\bmod 6^6$. It joins buckets whose power sum matches $F^6$ and generates its small local images from all primitive residue pairs. It verifies both raw counts and all 7,427 surviving triples and residuals individually. [Independent enumeration](enumerate_check.cpp) · [Result](enumerate-audit.txt)

## Prime factors and the six permutations

For an odd $p^e\parallel N$, the equality $H=Nt^6$ implies $p\nmid y$. Therefore $x/y$ is a root modulo $p^e$ of $h(T)=T^6+1+(T+1)^6$. If $p\nmid66$, the six fractional-linear images of any root under permutations of $x,y,-x-y$ are distinct roots. A fixed transposition would give the class of $(1,1,-2)$ up to permutation, whose sixth-power sum is 66. A fixed 3-cycle would give $T^2+T+1=0$ and $h(T)=3\bmod p$. For all 7,087 failures the independent verifier certifies the obstructing prime and computes $\gcd(h,T^p-T)$ modulo $p$, with a direct prime-power enumeration if a root fails to lift. There are 5,255 distinct prime-power certificates among those failures. [Prime certificates and heights](split.py) · [Independent gcd and primality checks](audit.py)

## Cubic descent

For primitive $x,y$, put $V=xy(x+y)$ and $D=(x-y)(2x+y)(x+2y)$. The identity
$$D^2+33V^2=2H=2Nt^6$$
puts $\alpha=D+V\sqrt{-33}$ in the ring $\mathbf Z[\sqrt{-33}]$. An odd prime dividing $V$ cannot divide $D$, as one sees by setting each of $x,y,x+y$ to zero in turn. Thus $(\alpha)$ and $(\bar\alpha)$ are coprime away from the ramified primes 2, 3 and 11. An unramified $p^e\parallel N$ must split, and the exponents of $(\alpha)$ above $p$ are $(e,0)$ or $(0,e)$ modulo 3. At a ramified $p$, the ideal exponent is $v_p(2N)\bmod3$, since the unique prime ideal there has norm $p$. All other ideal exponents are 0 modulo 3.

PARI certifies the class group is $C_2\times C_2$, with units $\{1,-1\}$. For any orientation of the split primes, let $I$ have the predicted ideal exponents modulo 3. The ideal $I^4$ is principal, its exponents agree with those of $(\alpha)$ modulo 3, and any generator $\beta$ represents the unique possible class of $\alpha$ modulo cubes for this orientation. Indeed, $(\alpha/\beta)=J^3$ implies $J$ principal because the class group has no 3-torsion. Both possible units are cubes. The implementation builds $\beta$ from generators of squares of split prime ideals, and verifies their norms and the norm of every representative. Across 340 targets there are 964 representatives. All 439 primes occurring in these sixth-power-free targets receive primality proofs.

At an auxiliary prime $p\nmid66N$, enumerate all projective source directions whose sixth-power sums are locally compatible with $N$ modulo $p$. The cubic residue of $\alpha$ is invariant under projective scaling because $D,V$ are cubic. For a split prime $p\equiv1\bmod3$, compare cubic characters in one component. If that component vanishes modulo $p$, its angular character follows from the other unit component and $\operatorname{Norm}(\alpha)=2Nt^6$. For an inert prime $p\equiv2\bmod3$, compare the cubic character in $\mathbf F_{p^2}$. The other types of auxiliary primes may be omitted. At an unramified $p\mid N$, use the roots of $h$ modulo $p$. Each determines the valuation class and unit cubic character in both split components by the same norm identity. Evaluate the representative by lifting a root of $r^2=-33$ to precision $p^{1+v_p(\operatorname{Norm}\beta)}$. This suffices to extract both leading units. For 315 targets the auxiliary primes already exclude all representatives. Sixteen more are excluded using primes of $N$. [Descent and local character tests](elements.py) · [Representative records for the first interval](free-100k-elements.jsonl) · [Representative records for the second interval](free-400k-elements.jsonl)

The final nine targets have full 2-Selmer data for the direct and reciprocal elliptic quotients. Eight have empty simultaneous local images. For $(F,A,B)=(354253,254388,158963)$, three choices of distinguished summand give collinear direct-quotient points. Their global Kummer labels must sum to zero, and the allowed labels admit no such triple. The certificate checks exact covering polynomials and the arithmetic of the relevant cubic field. [Nine computations](../r10-elliptic-selmer/free-balanced/scan.py) · [Nine outcomes](../r10-elliptic-selmer/free-balanced/results.txt) · [Three-point identity and positive control](../r10-elliptic-selmer/balanced/README.md)

## Positive points and bounds of the search

The reverse search tested all 21,886,129 primitive $0<x\le y,\ x+y\le12{,}000$ against 7,427 residuals. Two controls tested exact rational scales. The first recovers $H(1,132)=71^6+92^6+147^6$. The second recovers $H(44615,1407194)/127^6=4082246642448304586906898$, using a separate direction above the search limit. Ten modular signatures produced 19,849 candidate comparisons including the controls. Gcd reduction and exact sixth-root tests recovered both controls and yielded no five-to-one identity. As another constructive check, continued fractions of all CRT roots for the 340 split targets reconstruct 126,941 candidate directions with $2xy<M$, where $M$ is the odd part of $N$. None lifts. The all-height conclusion follows from the descents. [Point matching](pair.cc) · [Results](reverse-summary.txt)

For all 35 planted primitive shapes, the verifier computes an actual root of $z^3-\alpha/\beta$ in $\mathbf Q(\sqrt{-33})$ for a retained representative. They include the denominator-127 point, whose actual class index is 4. [Audit output](audit.json)

## Reproduction

The computations use a C++17 compiler, Python 3, SymPy and PARI/GP 2.17.2, with `gp` on PATH. Run from this directory. The independent verifier of the final nine imports the sibling elliptic-descent package.

```sh
g++ -O3 -std=c++17 scan.cpp -o /tmp/r11-scan
/tmp/r11-scan 1 100000 > free-100k.txt 2> free-100k.log
/tmp/r11-scan 100001 400000 > free-400k.txt 2> free-400k.log
python split.py free-100k && python split.py free-400k
python elements.py free-100k && python elements.py free-400k
python ../r10-elliptic-selmer/free-balanced/scan.py
python audit.py
sort -k1,1n -k2,2n -k3,3n free-100k.txt free-400k.txt > /tmp/r11-sorted-rows.txt
g++ -O3 -std=c++17 enumerate_check.cpp -o /tmp/r11-enumerate-check
/tmp/r11-enumerate-check /tmp/r11-sorted-rows.txt
g++ -O3 -std=c++17 pair.cc -o /tmp/r11-pair
/tmp/r11-pair 12000 free-100k.txt free-400k.txt
```
