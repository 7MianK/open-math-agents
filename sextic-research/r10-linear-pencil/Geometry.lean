import Mathlib

namespace FixedSumPencil

theorem discriminant_unit : ∀ a b : ZMod 3, a ≠ 0 ∨ b ≠ 0 →
    a^12 - 11*a^6*b^6 - b^12 ≠ 0 := by decide

theorem symmetric_identity (s u : ℚ) :
    32 * (((s^2+u)/2)^3 - 3*((s^2-u)/4)^2*((s^2+u)/2)) =
    u^3 + 15*s^2*u^2 + 15*s^4*u + s^6 := by ring

/-- The arithmetic input is the explicit rational point group of y² = x³+27. -/
theorem no_rational_root
    (points : ∀ x y : ℚ, y^2=x^3+27 → x=-3 ∧ y=0)
    (s u : ℚ) : u^3+15*s^2*u^2+15*s^4*u+s^6+32 ≠ 0 := by
  intro h
  let t := (s^2+u)/2
  let p := (s^2-u)/4
  have hrel : t^3 - 3*p^2*t = -1 := by
    dsimp [t,p]
    linear_combination (symmetric_identity s u + h) / 32
  have ht : t ≠ 0 := by intro hz; rw [hz] at hrel; norm_num at hrel
  have hcurve : (9*p/t)^2 = (3/t)^3+27 := by
    field_simp
    linear_combination -27*hrel
  obtain ⟨hx,hy⟩ := points _ _ hcurve
  have hp : p=0 := by field_simp at hy; linarith
  have hneg : t= -1 := by field_simp at hx; linarith
  dsimp [t] at hneg
  dsimp [p] at hp
  nlinarith [sq_nonneg s]

#print axioms discriminant_unit
#print axioms no_rational_root
end FixedSumPencil
