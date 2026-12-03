import Mathlib

/-! A Pythagorean triple sharing the cube class of a primitive diagonal sextic
point must have a leg divisible by seven. -/

namespace Sextic.Pythagorean.LegSeven
set_option synthInstance.maxSize 512

/-- Nonzero leg squares must agree, and the square of the product of all
three sides is necessarily 2. -/
theorem unit_leg_squares :
    ∀ a b f : ZMod 7, a * b ≠ 0 → a ^ 2 + b ^ 2 = f ^ 2 →
      a ^ 2 = b ^ 2 ∧ (a * b * f) ^ 2 = 2 := by
  decide +kernel

/-- For a primitive point all three bases are units and H has square 1. -/
theorem primitive_diagonal_residues :
    ∀ c d e H : ZMod 7, ¬(c = 0 ∧ d = 0 ∧ e = 0) →
      c ^ 6 + d ^ 6 + e ^ 6 = 3 * H ^ 2 →
      c ≠ 0 ∧ d ≠ 0 ∧ e ≠ 0 ∧ H ≠ 0 ∧ H ^ 2 = 1 := by
  decide +kernel

/-- The two distinct square residues cannot be joined by a ratio of cubes
unless both scale factors are zero in the residue field. -/
theorem incompatible_cube_scales :
    ∀ q H s t : ZMod 7, q ^ 2 = 2 → H ^ 2 = 1 →
      q * s ^ 3 = H * t ^ 3 → s = 0 ∧ t = 0 := by
  decide +kernel

theorem seven_dvd_leg_product {a b f c d e H s t : ℕ}
    (hpy : a ^ 2 + b ^ 2 = f ^ 2)
    (hsextic : c ^ 6 + d ^ 6 + e ^ 6 = 3 * H ^ 2)
    (hprimitive : ¬(7 ∣ c ∧ 7 ∣ d ∧ 7 ∣ e))
    (hclass : a * b * f * s ^ 3 = H * t ^ 3)
    (hcoprime : s.Coprime t) : 7 ∣ a * b := by
  by_contra hab
  have hcastPy := congrArg (fun k : ℕ => (k : ZMod 7)) hpy
  have hcastSextic := congrArg (fun k : ℕ => (k : ZMod 7)) hsextic
  have hcastClass := congrArg (fun k : ℕ => (k : ZMod 7)) hclass
  push_cast at hcastPy hcastSextic hcastClass
  have hab' : (a : ZMod 7) * b ≠ 0 := by
    intro h
    exact hab ((ZMod.natCast_eq_zero_iff (a * b) 7).mp (by simpa only [Nat.cast_mul] using h))
  have hprim' : ¬((c : ZMod 7) = 0 ∧ (d : ZMod 7) = 0 ∧ (e : ZMod 7) = 0) := by
    simpa only [ZMod.natCast_eq_zero_iff] using hprimitive
  have hproductsq := (unit_leg_squares a b f hab' hcastPy).2
  obtain ⟨_, _, _, _, hH⟩ := primitive_diagonal_residues c d e H hprim' hcastSextic
  obtain ⟨hs, ht⟩ := incompatible_cube_scales _ _ _ _ hproductsq hH hcastClass
  have hg := Nat.dvd_gcd ((ZMod.natCast_eq_zero_iff s 7).mp hs)
    ((ZMod.natCast_eq_zero_iff t 7).mp ht)
  rw [hcoprime] at hg
  exact (by decide : ¬ 7 ∣ 1) hg

private theorem zero_sum_of_two_squares :
    ∀ u v : ZMod 7, u^2 + v^2 = 0^2 → u = 0 ∧ v = 0 := by decide +kernel

/-- In a positive primitive Pythagorean triple, the divisible leg has
valuation a positive multiple of three. In particular it is divisible by 343.
Combine this with `seven_dvd_leg_product` and `primitive_diagonal_residues`. -/
theorem seven_cubed_on_one_leg {a b f H s t : ℕ}
    (ha : a ≠ 0) (hb : b ≠ 0) (hf : f ≠ 0) (hs : s ≠ 0) (ht : t ≠ 0)
    (hpy : a ^ 2 + b ^ 2 = f ^ 2) (hlegs : a.Coprime b)
    (hclass : a * b * f * s ^ 3 = H * t ^ 3) (hH : ¬7 ∣ H) (hleg : 7 ∣ a * b) :
    (343 ∣ a ∧ 3 ∣ padicValNat 7 a ∧ ¬7 ∣ b) ∨
      (343 ∣ b ∧ 3 ∣ padicValNat 7 b ∧ ¬7 ∣ a) := by
  have hp : Nat.Prime 7 := by decide
  let : Fact (Nat.Prime 7) := ⟨hp⟩
  have hboth : ¬(7 ∣ a ∧ 7 ∣ b) := by
    rintro ⟨h₁, h₂⟩
    have h := Nat.dvd_gcd h₁ h₂
    rw [hlegs] at h
    exact (by decide : ¬7 ∣ 1) h
  have hf_unit : ¬7 ∣ f := by
    intro h
    have hpy' := congrArg (fun k : ℕ => (k : ZMod 7)) hpy
    push_cast at hpy'
    rw [(ZMod.natCast_eq_zero_iff _ 7).mpr h] at hpy'
    obtain ⟨ha', hb'⟩ := zero_sum_of_two_squares _ _ hpy'
    exact hboth ⟨(ZMod.natCast_eq_zero_iff _ 7).mp ha', (ZMod.natCast_eq_zero_iff _ 7).mp hb'⟩
  have hHne : H ≠ 0 := fun h => hH (h ▸ dvd_zero _)
  have v := congrArg (padicValNat 7) hclass
  rw [padicValNat.mul (mul_ne_zero (mul_ne_zero ha hb) hf) (pow_ne_zero _ hs),
    padicValNat.mul (mul_ne_zero ha hb) hf, padicValNat.mul ha hb,
    padicValNat.mul hHne (pow_ne_zero _ ht), padicValNat.pow, padicValNat.pow,
    padicValNat.eq_zero_of_not_dvd hf_unit, padicValNat.eq_zero_of_not_dvd hH] at v
  rcases hp.dvd_mul.mp hleg with hda | hdb
  · have hnb : ¬7 ∣ b := fun h => hboth ⟨hda, h⟩
    rw [padicValNat.eq_zero_of_not_dvd hnb] at v
    have hpos := one_le_padicValNat_of_dvd ha hda
    exact Or.inl ⟨(padicValNat_dvd_iff_le (p := 7) (n := 3) ha).mpr (by omega), by omega, hnb⟩
  · have hna : ¬7 ∣ a := fun h => hboth ⟨h, hdb⟩
    rw [padicValNat.eq_zero_of_not_dvd hna] at v
    have hpos := one_le_padicValNat_of_dvd hb hdb
    exact Or.inr ⟨(padicValNat_dvd_iff_le (p := 7) (n := 3) hb).mpr (by omega), by omega, hna⟩

/-- A leg divisible by 343 and an opposite leg prime to 7 force the given
sharp lower bound. The proof uses the two factors f−b and f+b. -/
theorem hypotenuse_lower_bound {a b f : ℕ} (ha : a ≠ 0)
    (hpy : a ^ 2 + b ^ 2 = f ^ 2) (h343 : 343 ∣ a) (hb : ¬7 ∣ b) :
    58825 ≤ f := by
  have hfb : b < f := by
    by_contra! hle
    have hsq := Nat.pow_le_pow_left hle 2
    nlinarith [Nat.pos_of_ne_zero ha, Nat.pow_pos (Nat.pos_of_ne_zero ha) (n := 2)]
  have heq : (f-b) * (f+b) = a^2 := by
    have hsub := Nat.sub_add_cancel (Nat.le_of_lt hfb)
    nlinarith [congrArg (fun n : ℕ => n ^ 2) hsub]
  have hbig : 7^6 ∣ (f-b) * (f+b) := by
    obtain ⟨k, hk⟩ := h343
    refine ⟨k^2, ?_⟩
    rw [heq, hk]
    ring
  have hboth : ¬(7 ∣ f-b ∧ 7 ∣ f+b) := by omega
  have hp : Nat.Prime 7 := by decide
  by_cases hl : 7 ∣ f-b
  · have hr : ¬7 ∣ f+b := fun h => hboth ⟨hl, h⟩
    have h := ((hp.coprime_iff_not_dvd.mpr hr).pow_left 6).dvd_mul_right.mp hbig
    have hbound := Nat.le_of_dvd (Nat.sub_pos_of_lt hfb) h
    norm_num at hbound
    omega
  · have h := ((hp.coprime_iff_not_dvd.mpr hl).pow_left 6).dvd_mul_left.mp hbig
    have hbound := Nat.le_of_dvd (by omega : 0 < f + b) h
    norm_num at hbound
    omega

end Sextic.Pythagorean.LegSeven

#print axioms Sextic.Pythagorean.LegSeven.seven_dvd_leg_product
#print axioms Sextic.Pythagorean.LegSeven.seven_cubed_on_one_leg
