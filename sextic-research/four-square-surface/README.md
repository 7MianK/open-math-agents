# Rational four-square seeds with three prescribed summands

Fix a primitive unordered triple of positive integers b,c,d, and put T=b²+c²+d² and S=b⁶+c⁶+d⁶. A square-seed completion has positive rational U,E,F satisfying F²=U²+T and E⁶=F⁶−U⁶−S. Homogeneity permits arbitrary common rational scaling of the six bases.

Write t=3T, C=T³−S, D=T³−4S. The two equivalent identities used in the tests are E⁶=t(UF)²+C and 4E⁶=t(2U²+T)²+D.

## Local exclusion

Every p-adic candidate lies either in the affine chart vₚ(U)≥0 or at a pole vₚ(U)<0. In the affine chart we enumerate U modulo pᵏ, requiring F² and E⁶ to be represented at the same residue.

At a pole put z=1/U=pᵛw with w a p-adic unit. The square radicand after division by U² is 1+Tz². The sixth-power radicand after division by U⁶ is z²[A+B w²+C′w⁴] with A=3T, B=3T²p²ᵛ and C′=(T³−S)p⁴ᵛ. When a common power of p is removed from the three polynomial coefficients, its valuation is retained in the power test. If vₚ(B),vₚ(C′)≥vₚ(A)+δ with δ=1 for odd p and δ=3 for p=2, the squareclass of the bracket agrees with A. This holds for every larger v as well. Only primes for which A is a nonsquare in Qₚ are used, so the entire tail is then excluded. At smaller v all units w are tested in a finite residue ring. If a residue vanishes the test conservatively retains it.

## Global exclusion

For j=1,2 set X=tU² or X=tF² respectively, with Y=tUE³ or tFE³. Then Y²=X³±3T²X²+tCX. The other four curves are Mordell curves. For j=3,4 the two maps come from 4E⁶=t(2U²+T)²+D, direct and reciprocal in E. For j=5,6 they come from E⁶=t(UF)²+C. Their respective constant coefficients are −16t³D, 4t³D², −t³C, t³C². The six maps are tested on a planted nonintegral rational point in verify.py. The reconstruction checks E², the two other square conditions, and finally both defining identities.

A PARI ellrank upper bound of zero suffices only after every rational torsion point has been accounted for. Finite sampling on positive-rank curves does not count towards the exclusion total. The six direct tests leave one triple (13,17,25). Its separate descent is given below.

## Descent on the last triple

Here (b,c,d)=(13,17,25), T=1083, h=57, h²=3T, and D=T³−4S=3·5²·2370917. Set B=2E³+h(2U²+T)>0 and A=2E³−h(2U²+T). The identity AB=D implies B=dv⁶ for a positive rational v and a unique positive sixth-power-free integer d.

At any prime p not dividing 6hD, the valuation of B is a multiple of six. Indeed, if U is integral at p then E,A,B are integral and AB is a unit. At a pole the unique lowest term of E⁶ is h²U⁴. Thus 3vₚ(E)=2vₚ(U) is a multiple of six. Exactly one of A and B has this negative valuation since the leading terms in exactly one signed sum cancel. The valuations of the two factors add to vₚ(D). Outside the finite support both are consequently multiples of six.

We allow all six possible exponents at 2,3,5,19,2370917. This overcounts any actual possibilities at the small primes and gives 7,776 candidates. At every prime p≤1000 outside this support, compute all values of B modulo sixth powers. On the affine chart, the script checks F²=U²+T and E⁶=h²U²(U²+T)+C. On the pole chart enumerate all unit leading residues u₀ and e₀ satisfying e₀⁶=h²u₀⁴. If 2e₀³+2hu₀² is nonzero it gives the leading residue of B. If it vanishes, the conjugate leading residue 2e₀³−2hu₀² determines the leading residue of B by the product D. In both cases any removed valuation is a multiple of six. Direct enumeration of sixth-power cosets leaves four d. At 2370917 the same argument at poles shows that one valuation is 0 and the other 1 modulo six; at integral points each is 0 or 1 since their sum is 1. This removes two more d without any special valuation rule at the small primes.

Finally 4E³B=B²+D, hence X=4dEv², Y=4d²v⁶ gives Y²=X³−16d²D with Y>0. For each of the two remaining d, PARI computes a rank upper bound of zero and a torsion group of order at most two. All affine points of order two in the displayed model have Y=0. This exhausts the last fibre.

## Scope and reproduction

All 4,027 primitive unordered triples of positive integers b≤c≤d≤30 have been excluded, including arbitrary positive rational U,E,F and arbitrary common scale. If any three of the four square summands have such reduced base ratios, the seed cannot produce a sextic witness. These statements concern the locus satisfying F²=U²+b²+c²+d². They do not cover the general sextic problem.

The verifier recomputes the finite local conditions and runs all required rank and rational torsion computations. Run `python3 verify.py` in this directory, with Python 3, SymPy and the PARI/GP executable `gp` available. Set `GP` to an absolute executable path if needed. The recorded run used PARI/GP 2.17.2. Output is in results.txt. These computer-assisted checks are independent of Lean.
