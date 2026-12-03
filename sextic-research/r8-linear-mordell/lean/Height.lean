import Mathlib.Tactic
import Mathlib.FieldTheory.Finite.Basic

namespace SexticHeight

def quartic {R : Type*} [CommSemiring R] (a b : R) : R :=
  6 * (a^4 + b^4) + 15 * a * b * (a^2 + b^2) + 20 * a^2 * b^2

theorem quartic_to_biquadratic (a b q : ℚ) (hab : a + b ≠ 0)
    (hq : quartic a b = 6 * q^2) :
    (12 * q / (a+b)^2)^2 = 3 * (((a-b)/(a+b))^4 + 16*((a-b)/(a+b))^2 + 31) := by
  unfold quartic at hq
  field_simp [hab]
  linear_combination -24 * hq

theorem biquadratic_to_elliptic (s v : ℚ) (hv : v^2 = 3*(s^4 + 16*s^2 + 31)) :
    (3*s*v)^2 = (3*s^2)^3 + 48*(3*s^2)^2 + 279*(3*s^2) := by
  linear_combination 9 * s^2 * hv

theorem quartic_to_elliptic (a b q : ℚ) (ha : 0 < a) (hb : 0 < b)
    (hq : quartic a b = 6 * q^2) :
    let s := (a-b)/(a+b)
    let v := 12*q/(a+b)^2
    v^2 = 3*(s^4+16*s^2+31) ∧
      (3*s*v)^2 = (3*s^2)^3 + 48*(3*s^2)^2 + 279*(3*s^2) := by
  have hv := quartic_to_biquadratic a b q (by positivity) hq
  exact ⟨hv, biquadratic_to_elliptic _ _ hv⟩

private instance : Fact (Nat.Prime 883) := ⟨by norm_num⟩

set_option maxRecDepth 4096 in
theorem no_sixth_167 (x : ZMod 883) : x^6 ≠ 167 := by
  intro h
  have hx : x ≠ 0 := by
    intro he
    rw [he, zero_pow (by decide : 6 ≠ 0)] at h
    exact (by decide : (0 : ZMod 883) ≠ 167) h
  have hf : x^882 = 1 := ZMod.pow_card_sub_one_eq_one hx
  have he := congrArg (fun z : ZMod 883 => z^147) h
  change (x^6)^147 = 167^147 at he
  rw [← pow_mul] at he
  change x^882 = 167^147 at he
  rw [hf, show (167 : ZMod 883)^147 = 546 by decide] at he
  exact (by decide : (1 : ZMod 883) ≠ 546) he

/-- Modulo 883, every solution of the exceptional allocation has second input divisible by 883. -/
theorem exceptional_mod_883 (u v w : ZMod 883) (hv : v ≠ 0) :
    quartic (1766*u^6) (11421*v^6) ≠ 3552*w^6 := by
  intro h
  rw [show (1766 : ZMod 883) = 0 by decide] at h
  simp only [quartic, zero_mul, zero_pow (by decide : 4 ≠ 0), zero_pow (by decide : 2 ≠ 0),
    zero_add, mul_zero, add_zero, mul_pow] at h
  have hc : (6 : ZMod 883) * 11421^4 = 3552*167 := by decide
  have hh : w^6 = 167*(v^4)^6 := by
    apply mul_left_cancel₀ (show (3552 : ZMod 883) ≠ 0 by decide)
    calc
      3552*w^6 = 6 * (11421^4 * (v^6)^4) := h.symm
      _ = (6*11421^4) * (v^4)^6 := by ring
      _ = 3552 * (167 * (v^4)^6) := by rw [hc]; ring
  apply no_sixth_167 (w/v^4)
  rw [div_pow, hh, mul_div_cancel_right₀ _ (pow_ne_zero _ (pow_ne_zero _ hv))]

/-- The exceptional integral row cannot occur for a primitive pair of inputs. -/
theorem exceptional_primitive (u v w : ℕ) (hprim : Nat.Coprime (1766*u^6) (11421*v^6)) :
    quartic (1766*u^6) (11421*v^6) ≠ 3552*w^6 := by
  have hv : (v : ZMod 883) ≠ 0 := by
    intro h
    have hdv : 883 ∣ v := (ZMod.natCast_eq_zero_iff v 883).mp h
    have hda : 883 ∣ 1766*u^6 := dvd_mul_of_dvd_left (by decide : 883 ∣ 1766) _
    have hdb : 883 ∣ 11421*v^6 := dvd_mul_of_dvd_right (hdv.pow (by decide : 6 ≠ 0)) _
    have bad := Nat.dvd_gcd hda hdb
    rw [hprim.gcd_eq_one] at bad
    exact (by decide : ¬ (883 ∣ 1)) bad
  intro he
  apply exceptional_mod_883 (u : ZMod 883) v w hv
  simpa only [quartic, Nat.cast_add, Nat.cast_mul, Nat.cast_pow, Nat.cast_ofNat] using
    congrArg (fun t : ℕ => (t : ZMod 883)) he

private theorem centered (n d : ℤ) (h : n%d = 1 ∨ n%d = d-1) :
    ∃ i a : ℤ, n=d*i+a ∧ (a=1 ∨ a= -1) := by
  have e := Int.emod_add_mul_ediv n d
  obtain h | h := h
  · exact ⟨n/d, 1, by omega, Or.inl rfl⟩
  · exact ⟨n/d+1, -1, by rw [mul_add, mul_one]; omega, Or.inr rfl⟩

theorem index_bound (n : ℤ) (h324 : n%324=1 ∨ n%324=323)
    (h24010 : n%24010=1 ∨ n%24010=24009) (hp : n ≠ 1) (hm : n ≠ -1) :
    456191 ≤ |n| := by
  obtain ⟨i,a,hi,ha⟩ := centered n 324 h324
  obtain ⟨j,b,hj,hb⟩ := centered n 24010 h24010
  let t := 1408*j-19*i
  have he : n = 3889620*t + 228096*b - 228095*a := by
    dsimp [t]
    linear_combination -228095 * hi + 228096 * hj
  have hsign : n ≤ |n| ∧ -n ≤ |n| := ⟨le_abs_self n, neg_le_abs n⟩
  rcases ha with rfl | rfl <;> rcases hb with rfl | rfl <;> omega

#print axioms quartic_to_elliptic
#print axioms no_sixth_167
#print axioms exceptional_mod_883
#print axioms exceptional_primitive
#print axioms index_bound
end SexticHeight
