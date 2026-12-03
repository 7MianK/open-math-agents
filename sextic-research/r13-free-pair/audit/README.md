# Independent enumeration of the two free bases

The tested targets have a positive integral representative
\[
 F^6-A^6-B^6-C^6=d^6 N,\qquad
 0<A,B,C<F,\quad \gcd(F,A,B,C)=1 .
\]
The missing equation would represent \(N\) as a sum of two positive rational sixth powers. The integer \(d\) is the product of the primes in \(\{2,3,7\}\) whose unique unit among the five bases is allocated to one of \(A,B,C\). In full-mask mode \(d=42\). The small all-mask sweep also allows some or all of these units to belong to the free pair.

## Independent method

For each eligible \(F\), [direct.cpp](direct.cpp) loops through every individual integer \(1\le a<F\). Its mask is the set of primes \(p\in\{2,3,7\}\) at which it is a unit. At every prime in this mask the code checks \(a^6\equiv F^6\pmod{p^6}\) by direct arithmetic. At the remaining primes \(p\mid a\) by the construction of the mask. It forms all disjoint triples of masks and removes permutations for repeated masks, positive-sum violations and nonprimitive quadruples. The reference program instead builds precomputed sixth roots of unity in CRT progressions. The independent code also changes the ordering of the base masks and builds the odd local residue sets by normalizing a unit coordinate to 1. Every sixth power, three-term sum and exact division uses 128-bit arithmetic. The comparison below takes numerical minima/sorting only among the three interchangeable base labels. Multiplicities are retained.

For the allocation rule, write the free pair as \(s x,s y\) for coprime integral \(x,y\) and rational \(s\). For a rational solution the valuation of \(x^6+y^6\) is at most one at 2 and zero at 3 and 7. Since \(F,A,B,C\) are integers, \(s\) is integral at each of these places. Reducing the full equality modulo 8, 9 and 7, each sixth power is 0 or 1. Since there are only five terms, if \(p\mid F\) then all five terms vanish, contradicting primitivity of \((F,A,B,C)\). Exactly one base is a unit at each prime. When its place is among the three named bases, all four others contribute zero mod \(p^6\). This is precisely the congruence enforced in both enumerations.

## Local filters

Write \(e=v_p(N)\) and let \(n=N/p^e\) be the unit. At 2, the allowed cases are \(e=0\bmod6\) with \(n=1\bmod8\) or \(e=1\bmod6\) with \(n=1\bmod4\). A primitive pair consists of one odd and one even coordinate, or else has two odd coordinates. The odd sixth powers modulo 16 are 1 and 9. This gives exactly the three unit possibilities recorded in [finite.txt](finite.txt). A unit congruent to 1 modulo 8 is a sixth power in the 2-adics. Representatives with two odd coordinates are \((1,1)\) and \((1,3)\).

At 3, \(e=0\bmod6\) and \(n=1,2\bmod9\), according to the number of unit coordinates. Every unit equal to 1 modulo 9 is a sixth power over the 3-adics.

At \(p\ge5\) with \(p=3\bmod4\), two sixth powers cannot sum to zero on a primitive pair modulo \(p\), since \(-1\) is a nonsquare. Thus \(6\mid e\), and the residue of \(n\) must be represented. Normalizing one of the unit coordinates to 1 gives the independently tabulated residues \(u^6(1+t^6)\) with \(u\ne 0\). The resulting primitive solution lifts by Hensel's lemma at a unit coordinate. For \(p=1\bmod4\), \(-1=i^6\), where \(i^2=-1\). The corresponding primitive solution representing zero is smooth. Lifting it represents any given \(p\)-divisible target. A target which is a unit can first be multiplied by \(p^6\), and the resulting solution divided by \(p\).

Among primes below 400, only \(7,19,31,43,67,79,139,223\) impose further restrictions on the unit residue after the valuation test at primes \(p=3\bmod4\). [finite.py](finite.py) verifies this with exhaustive finite-field unit sets and checks the prime 2 and 3 classes independently. Conditions outside this prime range or rational representation of the surviving targets require further work beyond this enumeration.

## Reproduction

Run from the parent directory containing targets.cpp. The compile command leaves assertions enabled.

```sh
g++ -O3 -std=c++17 audit/direct.cpp -o /tmp/sextic-direct
/tmp/sextic-direct 1 3000 all > /tmp/sextic-all3k.txt 2> /tmp/sextic-all3k-counts.txt
/tmp/sextic-direct 1 20000 full > /tmp/sextic-full20k.txt 2> /tmp/sextic-full20k-counts.txt
/tmp/sextic-direct 20001 65000 full > /tmp/sextic-shell65k.txt 2> /tmp/sextic-shell65k-counts.txt
python3 audit/compare.py targets-all3k.txt /tmp/sextic-all3k.txt
python3 audit/compare.py targets-20k.txt /tmp/sextic-full20k.txt
python3 audit/compare.py targets-65k.txt /tmp/sextic-shell65k.txt
python3 audit/finite.py
```

## Independent check of the last Gaussian and Eisenstein sieves

The file [last.py](last.py) separately checks the terminal list in joint-65k.jsonl for the outer full-mask shell. It covers all 75 targets and 76 factor assignments in that file. For each factor assignment it takes one side on which every class is excluded. It verifies the norm of the proposed generators, coprimality of their two coordinates, the number of inequivalent unit orbits, and the actual inclusion of all six unit multiples in the Eisenstein case. Each such primitive norm representation puts the whole exponent of every split prime into exactly one of the two primes above it. The Gaussian ramified prime 2 allows one orientation. Unique factorization implies exactly the verified number of unit orbits, and Gaussian rotations preserve the symmetric quartic condition.

All 411 required local obstruction records use a prime to exponent one. The verifier expands the ring sixth powers by the binomial theorem on **all nonzero vectors** of the two-dimensional space over that prime, with no projective normalization. In the Gaussian case, the outputs are the two coefficients of a generator times a sixth power. Primitive outputs must satisfy the homogeneous quartic congruence. In the Eisenstein case both output coefficients must be squares and their sum must belong to the specified sixth-power class. All 411 obstructions hold. This last audit begins with the 75 recorded terminal targets. It does not regenerate the preceding two intermediate descent files.

```sh
python3 audit/last.py
```
