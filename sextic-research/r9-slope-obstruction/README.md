# Fixed cube slopes on the 437 ternary sextic fibres

For a normalized seed coefficient N=(F⁶−A⁶−B⁶)/42⁶, fix T=a/b in lowest terms with b>0 and a≥0. The sign of T gives the same curve. Set L=2Nb² and C=a²+2b². Upon putting v=bV the genus-two curve becomes v²=Lw⁶−C. The following tests allow all rational w, including arbitrarily large denominators. Rational points on a surviving fibre require additional work. They must meet further cubic conditions to give a point on the original ternary sextic.

| Maximum of a,b | Reduced slopes including 0 | All seed-slope rows | Locally obstructed | Everywhere locally soluble | Further ideal-class obstructions | Unresolved after these tests |
|---:|---:|---:|---:|---:|---:|---:|
| 30 | 556 | 242,972 | 239,929 | 3,043 | 76 | 2,967 |
| 60 | 2,204 | 963,148 | 953,290 | 9,858 | 274 | 9,584 |
| 100 | 6,088 | 2,660,456 | 2,635,482 | 24,974 | 760 | 24,214 |

The rows in local-H.jsonl and class-excluded-H.jsonl contain the zero-based seed index followed by a,b. Each of the latter entries gives a smooth projective genus-two curve locally soluble everywhere with no rational point. For every seed some odd valuation of N at a prime >7 makes L nonsquare over Q. This removes the geometric points at infinity over Q, and C>0 rules out w=0 over R.

## Local criterion

Write l=vₚ(L), d=vₚ(C), u=L/pˡ, c=C/pᵈ. If L or −C is a square in Qₚ there is a point at infinity or at w=0. Otherwise write k=vₚ(w) and e=l+6k−d. At odd p a nonzero e makes the dominant term determine the square class of the right side, so only e=0 can work. At equality the condition is the existence of a unit h such that u h⁶−c belongs to pᵈ(Qₚ²), allowing zero.

* For p≥5 and d odd this is equivalent to c/u being a sixth power modulo p. A root lifts by Hensel since p∤6. For d even it is equivalent to the existence of a unit h modulo p for which u h⁶−c is a square, including zero. For p≥17 the smooth projective genus-two reduction has a point by the Weil bound p+1−4√p>0. Under the preceding nonsquare hypotheses it lies away from infinity and h=0. The reduction is smooth, giving a lift.
* For p=3 the sixth powers of units form 1+9Z₃. Thus u h⁶−c ranges over u−c+9Z₃. The permitted residues modulo 9 are 0,1,4,7 for even d and 0,3 for odd d.
* For p=2 the sixth powers of units form 1+8Z₂. If |e|≥3, dominance again preserves the square class. For e=0 the required residues of u−c modulo 8 are 0,1,4 for even d and 0,2 for odd d. For 0<|e|≤2 the smaller valuation m=d+min(0,e) must be even, and the odd unit 2^max(e,0)u−2^max(−e,0)c must be 1 modulo 8.
* The real curve has points since L>0. At p≥17 not dividing LC, good reduction and the same Weil bound guarantee a point. The complete finite list of primes to test is therefore the divisors of 2·3·5·7·11·13·L·C.

Every point occurring only at w=0, infinity or at a simple root of Lw⁶−C has arbitrarily close affine points with w nonzero, by smoothness. At the special primes the descriptions of sixth powers follow from the structure of local units. All finite valuations k enter the criterion.

## Ideal-class obstruction

Let K=Q(√−C), and write α=v+√−C. For any rational solution, Norm(α)=Lw⁶. The principal fractional ideal (α) has class zero in Cl(K)/6Cl(K). For a prime p put ν=vₚ(L). At inert primes the prime ideal is principal. At a ramified prime the norm forces the exponent of the unique prime ideal to be ν modulo 6. At a split prime choose one prime ideal P; its conjugate has opposite class. Let r and s be the two valuations of α and put κ=vₚ(2)+vₚ(C)/2, which is an integer since p splits. Their sum is ν modulo 6. If r=s, their net contribution is zero and ν must be even. If r≠s, their minimum equals κ by α−ᾱ=2√−C. Hence the contribution to the class is one of ±(ν−2κ)[P]. This includes all denominator cases, including negative r,s. Every prime outside 2LC has only zero contribution modulo 6. If the finite sum of these class sets misses 0 there is no rational point.

The code uses bnfcertify on each of the 3,020 quadratic fields encountered at height 100 and PARI's bnfisprincipal for the class coordinates. The factorization file for the 437 N has an independent proving-isprime check in the accompanying ternary-brauer-r8 verification. The computation makes no rank assumptions.

## A concrete Hasse principle failure

Take (F,A,B)=(3779105,3764768,14337) and T=6. Then C=38 and N=59q with q=202809770895834100170224977. The smooth projective curve v²=2Nw⁶−38 has points over every completion of Q.

* At 2, 19/(59q)≡1 mod 8 is a sixth power of a 2-adic unit. This gives v=0.
* At 3,7,13,59, −38 has the respective nonzero square roots 1,2,1,27 modulo p. At q it does too, since q=x²+38y² with x=14161181518375 and y=244449375852 nonzero modulo q. Hensel gives w=0 in all five cases.
* At 5 and 19, 2N is a square unit, with roots 1 and 5 modulo p, respectively. The points at infinity lift. At 11, (w,v)=(1,5) lifts.
* All other finite primes are ≥17 with good reduction, and the real locus is nonempty.

The class group of Q(√−38) has order 6. Its reduced forms of discriminant −152 are (1,0,38), (2,0,19), (3,±2,13), (6,±4,7). The only ambiguous forms are the first two. The split prime 59 is represented by neither x²+38y² nor 2x²+19y². Its prime ideals consequently have nontrivial images in the order-three quotient Cl/3. The prime ideals over q are principal by the displayed norm representation. The ramified primes over 2 and 19 have order dividing 2. At 59, ν=1, κ=0, so it contributes one of the two nonzero classes. All the remaining primes contribute zero in Cl/3, contradicting principality. The nonsquare 2N rules out rational points at infinity. Script example.py checks the full arithmetic example, including the primality of 59 and q by multiplying factorized p−1 and verifying the Lucas criterion.

## The first seed

For (310385,235298,75087), the height-30 local survivors are 21/8 and 24/13. At height 100 the genus-two local tests allow 37 slopes. Among these T=60/71 is obstructed by ideal classes. Here C=13682=2·6841, Cl(Q(√−13682)) has order 72 and is cyclic. In the generator chosen by PARI, the two ramified classes are 36, and 71 is inert. For 3,103,13033379,32762407735103, one of the two conjugate prime ideals has class-coordinate 2,27,54,69 respectively. Only 3 can contribute a nonzero element modulo 3, and it must since ν=1. The other 36 are unresolved by these two tests.

The two maps of the genus-two fibre to Mordell curves are (X,Y)=(Lw²,Lv) on Y²=X³−L²C, and (X,Y)=(−C/w²,−Cv/w³) on Y²=X³+LC² for w≠0. A timed PARI ellrank experiment on the four curves for the first seed at height 30 supplied no proven rank bounds. No claim uses that experiment.

## Reproduction

Run python3 local.py 100 followed by python3 ideal.py 100 --gp /path/to/gp. Use 30 or 60 for the smaller tables. Run python3 example.py and python3 crosscheck.py for the independent example arithmetic and small normalized congruences. Input files are ../ternary-brauer-r8/{seeds,factors}.jsonl, with row ordering preserved.
