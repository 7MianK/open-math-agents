import Mathlib

namespace CubeProgression

/-- The rational map used in the two-isogeny certificate. -/
theorem to_mordell {a c : ℚ} (h : a ^ 3 + c ^ 3 = 2) :
    a + c ≠ 0 ∧ (9 * (a - c) / (a + c)) ^ 2 =
      (6 / (a + c)) ^ 3 - 27 := by
  have hs : a + c ≠ 0 := by
    intro hzero
    have hc : c = -a := by linarith
    rw [hc] at h
    ring_nf at h
    contradiction
  refine ⟨hs, ?_⟩
  field_simp
  linear_combination 108 * h

/-- Classification given the finite rational points on the Mordell curve. -/
theorem classify_from_mordell
    (points : ∀ X Y : ℚ, Y ^ 2 = X ^ 3 - 27 → X = 3 ∧ Y = 0)
    {x y z : ℚ} (h : x ^ 3 + y ^ 3 = 2 * z ^ 3) :
    (z = 0 ∧ x = -y) ∨ (x = z ∧ y = z) := by
  by_cases hz : z = 0
  · refine Or.inl ⟨hz, (Odd.strictMono_pow (R := ℚ) (by decide : Odd 3)).injective ?_⟩
    simp [hz] at h
    linear_combination h
  · have he : (x / z) ^ 3 + (y / z) ^ 3 = 2 := by
      field_simp
      linear_combination h
    obtain ⟨hs, hP⟩ := to_mordell he
    obtain ⟨hX, hY⟩ := points _ _ hP
    have hsum := (div_eq_iff hs).mp hX
    have hdiff := (div_eq_iff hs).mp hY
    have h₁ : x / z = 1 := by linarith
    have h₂ : y / z = 1 := by linarith
    exact Or.inr ⟨by simpa using (div_eq_iff hz).mp h₁,
      by simpa using (div_eq_iff hz).mp h₂⟩

/-- The descent homogeneous space of squareclass 3 has no 3-primitive point. -/
theorem dual_class_three_mod_27 :
    ∀ u v n : Fin 27, n ^ 2 = 3 * u ^ 4 - 18 * u ^ 2 * v ^ 2 - 9 * v ^ 4 →
      u.val % 3 = 0 ∧ v.val % 3 = 0 := by
  decide +kernel

/-- The conclusion of the Nagell–Lutz test for this particular Mordell curve. -/
theorem integral_torsion_test {X Y : ℤ} (h : Y ^ 2 = X ^ 3 - 27)
    (hdiv : Y = 0 ∨ Y ^ 2 ∣ 19683) : X = 3 ∧ Y = 0 := by
  have hodd : Odd 3 := by decide
  rcases hdiv with hy | hd
  · refine ⟨hodd.strictMono_pow.injective ?_, hy⟩
    rw [hy] at h
    norm_num at h ⊢
    omega
  · have hbound := Int.le_of_dvd (by decide : (0 : ℤ) < 19683) hd
    have hlo : 3 ≤ X := hodd.pow_le_pow.mp (by nlinarith [sq_nonneg Y])
    have hhi : X < 28 := hodd.pow_lt_pow.mp (by nlinarith)
    rw [h] at hd
    interval_cases X <;> norm_num at hd

end CubeProgression
