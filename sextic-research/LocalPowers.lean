import Mathlib.NumberTheory.Padics.Hensel
import Mathlib.NumberTheory.Padics.RingHoms
import Mathlib.Data.ZMod.QuotientRing
import Mathlib.Tactic

/-!
# Fixed summands passing every power of each prime in a prescribed finite set

For any positive m, let b = 6m and t = 1 + b⁶ + (2b)⁶ + (3b)⁶.
The five bases are 1, b, 2b, 3b, bt. Their sixth-power sum is a sixth
power in every p-adic integer ring for p dividing m, yet it lies strictly
between consecutive sixth powers of natural numbers.
-/

namespace Sextic.LocalPowers

open Polynomial

theorem local_sixth_root {p : ℕ} [Fact p.Prime] (t : ℤ_[p]) :
    ∃ z : ℤ_[p], z ^ 6 = 1 + (6 : ℤ_[p]) ^ 2 * (t * p) := by
  let F : Polynomial ℤ_[p] := X ^ 6 - C (1 + 6 ^ 2 * (t * p))
  have hsmall : ‖t * (p : ℤ_[p])‖ < 1 :=
    PadicInt.norm_lt_one_mul (PadicInt.norm_natCast_lt_one_iff.mpr (dvd_refl p))
  have hsix : 0 < ‖(6 : ℤ_[p])‖ ^ 2 :=
    pow_pos (norm_pos_iff.mpr (by norm_num)) _
  have hvalue : aeval (1 : ℤ_[p]) F = -(6^2 * (t * p)) := by simp [F]
  have hderiv : aeval (1 : ℤ_[p]) F.derivative = 6 := by
    simp [F, Polynomial.derivative_pow]
  obtain ⟨z, hz, _⟩ := hensels_lemma (F := F) (a := (1 : ℤ_[p])) (by
    rw [hvalue, hderiv, norm_neg, norm_mul, norm_pow]
    exact (mul_lt_mul_of_pos_left hsmall hsix).trans_eq (mul_one _))
  exact ⟨z, sub_eq_zero.mp (by simpa [F] using hz)⟩

def partialSum (b : ℕ) := 1 + b^6 + (2*b)^6 + (3*b)^6

def total (b : ℕ) := partialSum b + (b * partialSum b)^6

theorem local_at_divisors {p m : ℕ} [Fact p.Prime] (hp : p ∣ m) :
    ∃ z : ℤ_[p], z^6 = (total (6*m) : ℤ_[p]) := by
  obtain ⟨k, rfl⟩ := hp
  let t := partialSum (6*(p*k))
  obtain ⟨z, hz⟩ := local_sixth_root (p := p)
      ((6 : ℤ_[p]) ^ 4 * k ^ 6 * p ^ 5 * (794 + (t : ℤ_[p]) ^ 6))
  refine ⟨z, hz.trans ?_⟩
  change _ = ((partialSum (6 * (p*k)) + (6*(p*k) * t)^6 : ℕ) : ℤ_[p])
  rw [partialSum]
  push_cast
  ring

theorem locally_mod_prime_powers {p m : ℕ} [Fact p.Prime] (hp : p ∣ m) (r : ℕ) :
    ∃ z : ZMod (p ^ r), z^6 = (total (6*m) : ZMod (p^r)) := by
  obtain ⟨x, hx⟩ := local_at_divisors hp
  exact ⟨PadicInt.toZModPow r x, by simpa using congrArg (PadicInt.toZModPow r) hx⟩

/-- One fixed five-tuple has a sixth root modulo every positive modulus
    supported on the prime factors of m, with no bound on their exponents. -/
theorem locally_mod_supported {m N : ℕ} (hN : N ≠ 0)
    (h : ∀ p ∈ N.primeFactors, p ∣ m) :
    ∃ z : ZMod N, z^6 = (total (6*m) : ZMod N) := by
  classical
  let E := ZMod.equivPi (n := N) hN
  have component (i : N.primeFactors) :
      ∃ z : ZMod (i.val ^ N.factorization i.val),
        z^6 = (total (6*m) : ZMod (i.val ^ N.factorization i.val)) := by
    let : Fact i.val.Prime := ⟨Nat.prime_of_mem_primeFactors i.property⟩
    exact locally_mod_prime_powers (h i.val i.property) _
  choose roots hroots using component
  refine ⟨E.symm roots, E.injective ?_⟩
  rw [map_pow, E.apply_symm_apply, map_natCast]
  ext i
  exact hroots i

theorem locally_mod_every_power {m : ℕ} (hm : 0 < m) (r : ℕ) :
    ∃ z : ZMod (m ^ r), z^6 = (total (6*m) : ZMod (m^r)) := by
  apply locally_mod_supported (pow_ne_zero _ hm.ne')
  intro p hp
  exact (Nat.prime_of_mem_primeFactors hp).dvd_of_dvd_pow (Nat.dvd_of_mem_primeFactors hp)

theorem positive_distinct {b : ℕ} (hb : 2 ≤ b) :
    0 < (1 : ℕ) ∧ 1 < b ∧ b < 2*b ∧ 2*b < 3*b ∧ 3*b < b * partialSum b := by
  have hb6 : 2^6 ≤ b^6 := Nat.pow_le_pow_left hb 6
  have ht : 3 < partialSum b := by unfold partialSum; omega
  exact ⟨by decide, by omega, by omega, by omega,
    by rw [Nat.mul_comm 3 b]; exact Nat.mul_lt_mul_of_pos_left ht (by omega)⟩

theorem strictly_between {b : ℕ} (hb : 1 ≤ b) :
    (b * partialSum b)^6 < total b ∧ total b < (b * partialSum b + 1)^6 := by
  let t := partialSum b
  let a := b*t
  have htpos : 0 < t := by dsimp [t, partialSum]; omega
  have hta : t ≤ a := by dsimp [a]; simpa using Nat.mul_le_mul_right t hb
  have hab : a ≤ a^5 := Nat.le_self_pow (by decide) a
  change a^6 < t + a^6 ∧ t + a^6 < (a+1)^6
  constructor
  · omega
  · calc t + a^6 ≤ a^5 + a^6 := Nat.add_le_add_right (hta.trans hab) _
         _ < (a+1)^6 := by nlinarith [Nat.zero_le (a^2), Nat.zero_le (a^3), Nat.zero_le (a^4)]

theorem no_natural_sixth_root {b : ℕ} (hb : 1 ≤ b) :
    ¬∃ z : ℕ, z^6 = total b := by
  obtain ⟨hlo,hhi⟩ := strictly_between hb
  rintro ⟨z,hz⟩
  by_cases hle : z ≤ b * partialSum b
  · have := Nat.pow_le_pow_left hle 6
    omega
  · have hpow : (b * partialSum b + 1)^6 ≤ z^6 := Nat.pow_le_pow_left (by omega) _
    omega

end Sextic.LocalPowers
