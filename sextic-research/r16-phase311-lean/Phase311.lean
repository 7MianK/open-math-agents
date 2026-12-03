import Mathlib.NumberTheory.FLT.Three
import Mathlib.Tactic

namespace Phase311

private theorem coprime_hypotenuse {a b f : ℕ} (hab : a.Coprime b)
    (h : a ^ 2 + b ^ 2 = f ^ 2) : a.Coprime f := by
  have h' : a.Coprime (a ^ 2 + b ^ 2) :=
    (Nat.Coprime.of_dvd_left (dvd_pow_self a (by decide : 2 ≠ 0))
      (Nat.coprime_self_add_right.mpr ((hab.pow_left 2).pow_right 2)))
  rw [h] at h'
  exact h'.of_dvd_right (dvd_pow_self f (by decide : 2 ≠ 0))

private theorem cube_factor {a b c : ℕ} (hab : a.Coprime b)
    (h : a * b = c ^ 3) : ∃ x : ℕ, a = x ^ 3 :=
  exists_eq_pow_of_mul_eq_pow (Nat.isUnit_iff.mpr hab.gcd_eq_one) h

private theorem primitive {a b f c : ℕ} (ha : 0 < a) (hb : 0 < b) (hf : 0 < f)
    (hab : a.Coprime b) (hpy : a ^ 2 + b ^ 2 = f ^ 2) (hprod : a * b * f = c ^ 3) :
    False := by
  have haf := coprime_hypotenuse hab hpy
  have hbf := coprime_hypotenuse hab.symm (by simpa [add_comm] using hpy)
  obtain ⟨x, hx⟩ := cube_factor (hab.mul_right haf) (by simpa [mul_assoc] using hprod)
  obtain ⟨y, hy⟩ := cube_factor (hab.symm.mul_right hbf)
    (by simpa [mul_comm, mul_left_comm, mul_assoc] using hprod)
  obtain ⟨z, hz⟩ := cube_factor (haf.symm.mul_right hbf.symm)
    (by simpa [mul_comm, mul_left_comm, mul_assoc] using hprod)
  have hn {u v : ℕ} (hv : 0 < v) (hu : v = u ^ 3) : u ≠ 0 := by
    rintro rfl
    simp_all
  apply fermatLastTheoremThree (x ^ 2) (y ^ 2) (z ^ 2)
    (pow_ne_zero _ (hn ha hx)) (pow_ne_zero _ (hn hb hy)) (pow_ne_zero _ (hn hf hz))
  rw [hx, hy, hz] at hpy
  simpa only [← pow_mul] using hpy

/-- The three sides of a positive Pythagorean triangle cannot have a cubic product. -/
theorem pythagorean_product_ne_cube {a b f : ℕ} (ha : 0 < a) (hb : 0 < b)
    (hpy : a ^ 2 + b ^ 2 = f ^ 2) (c : ℕ) : a * b * f ≠ c ^ 3 := by
  intro hprod
  obtain ⟨g, u, v, hg, huv, hau, hbv⟩ :=
    Nat.exists_coprime' (Nat.gcd_pos_of_pos_left b ha)
  have hgf : g ∣ f := by
    apply (Nat.pow_dvd_pow_iff (by decide : 2 ≠ 0)).mp
    refine ⟨u ^ 2 + v ^ 2, ?_⟩
    rw [← hpy, hau, hbv]
    ring
  obtain ⟨w, hfw⟩ := hgf
  have hgc : g ∣ c := by
    apply (Nat.pow_dvd_pow_iff (by decide : 3 ≠ 0)).mp
    refine ⟨u * v * w, ?_⟩
    rw [← hprod, hau, hbv, hfw]
    ring
  obtain ⟨t, hct⟩ := hgc
  have hu : 0 < u := Nat.pos_of_ne_zero (fun h => by simp [hau, h] at ha)
  have hv : 0 < v := Nat.pos_of_ne_zero (fun h => by simp [hbv, h] at hb)
  have hpy' : u ^ 2 + v ^ 2 = w ^ 2 := by
    apply Nat.mul_left_cancel (pow_pos hg 2)
    calc g ^ 2 * (u ^ 2 + v ^ 2) = a ^ 2 + b ^ 2 := by rw [hau, hbv]; ring
      _ = f ^ 2 := hpy
      _ = g ^ 2 * w ^ 2 := by rw [hfw]; ring
  have hw : 0 < w := by
    by_contra! h
    have : w = 0 := by omega
    simp [this] at hpy'
    omega
  apply primitive hu hv hw huv hpy' (c := t)
  apply Nat.mul_left_cancel (pow_pos hg 3)
  calc g ^ 3 * (u * v * w) = a * b * f := by rw [hau, hbv, hfw]; ring
    _ = c ^ 3 := hprod
    _ = g ^ 3 * t ^ 3 := by rw [hct]; ring

/-- A Pythagorean pair cannot be completed to five sixth powers by three equal terms. -/
theorem pythagorean_three_equal_excluded {a b c f : ℕ} (ha : 0 < a) (hb : 0 < b)
    (hpy : a ^ 2 + b ^ 2 = f ^ 2) : a ^ 6 + b ^ 6 + 3 * c ^ 6 ≠ f ^ 6 := by
  intro h6
  apply pythagorean_product_ne_cube ha hb hpy c
  apply Nat.pow_left_injective (by decide : 2 ≠ 0)
  have hf : f ^ 6 = (a ^ 2 + b ^ 2) ^ 3 := by rw [hpy]; ring
  calc (a * b * f) ^ 2 = a ^ 2 * b ^ 2 * f ^ 2 := by ring
    _ = a ^ 2 * b ^ 2 * (a ^ 2 + b ^ 2) := by rw [hpy]
    _ = (c ^ 3) ^ 2 := by nlinarith only [h6, hf]

#print axioms pythagorean_product_ne_cube
#print axioms pythagorean_three_equal_excluded

end Phase311
