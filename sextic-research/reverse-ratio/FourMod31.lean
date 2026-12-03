import Mathlib

namespace Sextic.ReverseRatio

private def residues (i : Fin 6) : Nat := #[0, 1, 2, 4, 8, 16][i]

private theorem in_residues (n : Nat) : ∃ i : Fin 6, n^6 % 31 = residues i := by
  have h : ∀ r : Fin 31, ∃ i : Fin 6, r.val^6 % 31 = residues i := by decide +kernel
  simpa only [← Nat.pow_mod] using h ⟨n % 31, Nat.mod_lt _ (by decide)⟩

private theorem four_zeros {a b c d : Nat}
    (h : 31 ∣ a^6 + b^6 + c^6 + d^6) :
    31 ∣ a ∧ 31 ∣ b ∧ 31 ∣ c ∧ 31 ∣ d := by
  obtain ⟨i, hi⟩ := in_residues a
  obtain ⟨j, hj⟩ := in_residues b
  obtain ⟨k, hk⟩ := in_residues c
  obtain ⟨l, hl⟩ := in_residues d
  have table : ∀ i j k l : Fin 6,
      (residues i + residues j + residues k + residues l) % 31 = 0 →
      residues i = 0 ∧ residues j = 0 ∧ residues k = 0 ∧ residues l = 0 := by decide +kernel
  have hr : (residues i + residues j + residues k + residues l) % 31 = 0 := by
    rw [← hi, ← hj, ← hk, ← hl]
    have he := (((Nat.mod_modEq (a^6) 31).add (Nat.mod_modEq (b^6) 31)).add
      (Nat.mod_modEq (c^6) 31)).add (Nat.mod_modEq (d^6) 31)
    have he' : (a^6%31 + b^6%31 + c^6%31 + d^6%31)%31 = (a^6+b^6+c^6+d^6)%31 := he
    exact he'.trans (Nat.mod_eq_zero_of_dvd h)
  obtain ⟨ha,hb,hc,hd⟩ := table i j k l hr
  have lift (n : Nat) (hz : n^6 % 31 = 0) : 31 ∣ n :=
    (by decide : Nat.Prime 31).dvd_of_dvd_pow (Nat.dvd_of_mod_eq_zero hz)
  exact ⟨lift a (hi.trans ha), lift b (hj.trans hb), lift c (hk.trans hc), lift d (hl.trans hd)⟩

theorem must_divide_all {a b c d : Nat}
    (h : 31 ∣ a^6 + b^6 + c^6 + d^6) :
    31 ∣ a ∧ 31 ∣ b ∧ 31 ∣ c ∧ 31 ∣ d := four_zeros h

theorem must_divide_sixth_power {a b c d : Nat}
    (h : 31 ∣ a^6 + b^6 + c^6 + d^6) :
    31^6 ∣ a^6 + b^6 + c^6 + d^6 := by
  obtain ⟨⟨w,rfl⟩,⟨x,rfl⟩,⟨y,rfl⟩,⟨z,rfl⟩⟩ := four_zeros h
  exact ⟨w^6+x^6+y^6+z^6, by ring⟩

private theorem valuation_aux (s : Nat) (a b c d : Nat) (hpos : 0 < s)
    (hs : s = a^6 + b^6 + c^6 + d^6) : 6 ∣ padicValNat 31 s := by
  let : Fact (Nat.Prime 31) := ⟨by decide⟩
  induction s using Nat.strong_induction_on generalizing a b c d with
  | h s ih =>
    by_cases hp : 31 ∣ s
    · obtain ⟨⟨w,rfl⟩,⟨x,rfl⟩,⟨y,rfl⟩,⟨z,rfl⟩⟩ := four_zeros (hs ▸ hp)
      let r := w^6 + x^6 + y^6 + z^6
      have he : s = 31^6*r := by rw [hs]; dsimp [r]; ring
      have hr : 0 < r := by
        by_contra! h
        have hz : r = 0 := by omega
        have hs0 : s = 0 := by rw [he, hz, Nat.mul_zero]
        omega
      have hlt : r < s := by rw [he]; norm_num; omega
      have hi := ih r hlt w x y z hr rfl
      rw [he, padicValNat.mul (by decide) (by omega), padicValNat.pow, padicValNat_self, mul_one]
      exact dvd_add dvd_rfl hi
    · simp [padicValNat.eq_zero_of_not_dvd hp]

theorem six_dvd_four_valuation (a b c d : Nat) (h : 0 < a^6+b^6+c^6+d^6) :
    6 ∣ padicValNat 31 (a^6+b^6+c^6+d^6) :=
  valuation_aux _ a b c d h rfl

theorem ratio_obstruction {k h a b c d : Nat} (hk : 0 < k) (hh : 0 < h)
    (he : k*h^6 = a^6+b^6+c^6+d^6) : 6 ∣ padicValNat 31 k := by
  let : Fact (Nat.Prime 31) := ⟨by decide⟩
  have hp : 0 < a^6+b^6+c^6+d^6 := he ▸ Nat.mul_pos hk (Nat.pow_pos hh)
  have hv := six_dvd_four_valuation a b c d hp
  rw [← he, padicValNat.mul (by omega) (by positivity), padicValNat.pow] at hv
  omega

/-- The omitted base has ratio E/F to the right-hand base, at any positive scale h. -/
theorem five_ratio_obstruction {F E h a b c d : Nat} (hlt : E < F) (hh : 0 < h)
    (he : a^6+b^6+c^6+d^6 + (E*h)^6 = (F*h)^6) :
    6 ∣ padicValNat 31 (F^6-E^6) := by
  have hpow : E^6 < F^6 := Nat.pow_lt_pow_left hlt (by decide)
  apply ratio_obstruction (a := a) (b := b) (c := c) (d := d) (Nat.sub_pos_of_lt hpow) hh
  rw [Nat.sub_mul, ← Nat.mul_pow, ← Nat.mul_pow]
  omega

end Sextic.ReverseRatio

#print axioms Sextic.ReverseRatio.five_ratio_obstruction
