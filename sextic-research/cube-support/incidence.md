# Constraints shared by the five omitted sums

Let a primitive sextic solution have right-hand base F and summand bases a₁ through a₅. Write Kᵢ = F⁶ − aᵢ⁶ and S = {2, 73, 4861}. Call a prime an incidence for index i if it is outside S and its valuation in Kᵢ is nonzero modulo 3. The [twist certificates](certify.txt) give at least two incidences for every index.

An odd prime p divides at most four of the five Kᵢ. Otherwise all aᵢ⁶ equal F⁶ modulo p. The original equation implies 4F⁶ = 0 modulo p. This makes every base divisible by p, contradicting primitivity. Consequently the five sums require **at least three distinct primes outside S**.

Moreover at p = 3 and 7 there is just one unit summand, since nonzero sixth powers modulo 9 and 7 are 1. Thus each of 3 and 7 can divide at most one of the Kᵢ. At least eight incidences across the five indices must come from outside {2, 3, 7, 73, 4861}. At least two distinct primes are required there. If exactly two occur, each divides four of the Kᵢ. For such a prime, F must be a unit: if F and four bases vanished modulo p, then the fifth would vanish by the equation. If aⱼ is the remaining base, dividing the equation by F⁶ yields (aⱼ/F)⁶ = −3 modulo p. Hence both primes must admit a sixth root of −3.

[Lean proof of the two finite-field identities](Incidence.lean) · [Lean axiom check](incidence-check.txt)
