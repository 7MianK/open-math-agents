import Mathlib.Data.ZMod.Basic
import Mathlib.Tactic

/-!
# Nonzero and unit solutions of the sixth-power congruence

Consider a₁⁶ + a₂⁶ + a₃⁶ + a₄⁶ + a₅⁶ = z⁶ modulo a positive integer m.

1. All six residues can be units exactly when 3 ∤ m, 7 ∤ m and 8 ∤ m.
2. All six residues can be nonzero exactly when m is outside {1, 3, 7}.

Both statements allow primitive, positive, strictly increasing integer representatives,
with z larger than all five bases. Strict ordering is for the representatives. Several
residues may coincide. The full classification has the following mathematical proof.
The Lean declarations below verify the finite computations used in it.

## Proof of the unit criterion

Modulo 3 or 7 every unit has sixth power 1, and the same holds for odd residues
modulo 8. Five copies of 1 cannot sum to 1 in these three rings. Conversely, all
ones work modulo 2 and 4. For any prime p ≥ 5 other than 7, it suffices to find
five nonzero sixth powers in the field F_p whose sum is itself a nonzero sixth
power. Normalize the right side to 1 by scaling.

Write S for the multiplicative subgroup of nonzero sixth powers in F_p.
Write kS for its k-fold additive sumset. If p ≡ 1 mod 4, −1 belongs to S:
cyclicity of F_p× shows gcd(6,p−1) divides (p−1)/2. Three copies of 1 and
two copies of −1 then work. For p ≡ 11 mod 12, cubing is bijective and
S is the set of nonzero squares. Thus |S|=(p−1)/2. The Cauchy–Davenport
bound |5S| ≥ min(p,5|S|−4) gives 5S=F_p.

It remains to handle p ≡ 7 mod 12. Put n=(p−1)/6, an odd integer. Suppose
5S misses S. Then 4S misses S−S. In particular 0 is absent from 4S.
Multiplication by S preserves 4S, so its cardinality is a multiple of n.
Cauchy–Davenport gives |4S| ≥ 4n−3. For n ≥ 4 this implies |4S| ≥ 4n.
Consequently |S−S| ≤ 2n+1. The nonzero differences form a nonempty union
of cosets of the group ±S of order 2n. Thus they form a single coset of ±S.

Let χ be a complex multiplicative character of order 3 on F_p×, extended
by χ(0)=0. Its kernel is ±S, so χ is constant on all nonzero differences
of elements of S. For distinct a,b the correlation

  ∑ₓ χ(x−a) conjugate(χ(x−b))

is −1: the term at b vanishes and x ↦ (x−a)/(x−b) maps F_p minus {b}
bijectively to F_p minus {1}. The sum of χ on F_p vanishes since χ is
nontrivial. For a=b the correlation is p−1. Summing over a,b in S gives

  ∑ₓ |∑ₐ∈S χ(x−a)|² = n(p−n).

For x in S each inner sum has magnitude n−1. Thus (n−1)² ≤ p−n = 5n+1,
so n ≤ 7. The only primes of the remaining form are 7, 19, 31 and 43.
Seven already fails. The declarations below give witnesses for the other three.

For p ≥ 5, the right-hand variable at a unit solution has derivative 6z⁵,
a unit modulo p. Hensel lifting therefore gives a unit solution at every
power of p, keeping the five base representatives fixed. The Chinese
remainder theorem combines solutions coordinatewise. Multiplying all six
coordinates by the inverse of the first residue gives first base 1.
Adding suitable multiples of m to the other five positive representatives
makes them strictly increasing. With first base 1 their gcd is 1.

## Proof of the nonzero criterion

If p² divides m, take b=m/p. Then 0<b<m and m divides b². The five
residue classes 1,b,b,b,b with right side 1 work; positive increasing
primitive representatives follow as above. If m is squarefree with a
prime q other than 3 or 7, choose an all-unit solution modulo q and scale
its first coordinate to 1. At every other prime divisor use
(1,0,0,0,0;1). The Chinese remainder theorem gives a solution with all
coordinates nonzero modulo m because each is nonzero modulo q. Again the
first base may be 1. Among the remaining squarefree moduli, 21 admits
the last witness below; the bases 7 and 15 ensure gcd 1. Modulo 3 and 7
all nonzero residues are units, and modulo 1 no residue is nonzero.

The Cauchy–Davenport theorem used above is available in Mathlib as
`ZMod.cauchy_davenport`. The subgroup and character argument is a
written proof. The companion LocalPowers.lean separately kernel-checks a
fixed primitive five-tuple for every modulus supported on a chosen finite
set of primes, together with its failure as an equality of natural numbers.
-/

namespace Sextic.UnitCongruences

def sixSum (a b c d e : ℕ) := a^6 + b^6 + c^6 + d^6 + e^6

theorem small_prime_witnesses :
    sixSum 2 2 2 2 4 % 19 = 1 ∧
    sixSum 2 2 3 4 8 % 31 = 1 ∧
    sixSum 2 3 3 4 5 % 43 = 1 := by decide

theorem witness_mod_21 :
    sixSum 7 15 28 49 70 % 21 = 85^6 % 21 ∧ Nat.gcd 7 15 = 1 := by decide

theorem unit_sixth_powers :
    (∀ x : Fin 3, x ≠ 0 → x.val ^ 6 % 3 = 1) ∧
    (∀ x : Fin 7, x ≠ 0 → x.val ^ 6 % 7 = 1) ∧
    (∀ x : Fin 8, x.val % 2 = 1 → x.val ^ 6 % 8 = 1) := by decide

end Sextic.UnitCongruences
