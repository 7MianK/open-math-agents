import Mathlib

namespace Sextic.CubeSupport

variable {K : Type*} [Field K]

/-- In a primitive reduction, if four summands have the target's sixth
power, the target is a unit and the fifth ratio is a sixth root of -3. -/
theorem four_matching {a b c d e f : K}
    (hs : a^6 + b^6 + c^6 + d^6 + e^6 = f^6)
    (hprim : ¬ (a = 0 ∧ b = 0 ∧ c = 0 ∧ d = 0 ∧ e = 0 ∧ f = 0))
    (ha : a^6 = f^6) (hb : b^6 = f^6) (hc : c^6 = f^6) (hd : d^6 = f^6) :
    f ≠ 0 ∧ (e/f)^6 = -3 := by
  rw [ha, hb, hc, hd] at hs
  have he : e^6 = -3 * f^6 := by linear_combination hs
  have hf : f ≠ 0 := by
    intro hz
    apply hprim
    simp [hz] at ha hb hc hd he
    exact ⟨ha, hb, hc, hd, he, hz⟩
  refine ⟨hf, ?_⟩
  rw [div_pow, he]
  field_simp

/-- In odd characteristic, a primitive reduction cannot match the target
at all five summands simultaneously. -/
theorem not_all_matching {a b c d e f : K} (hfour : (4 : K) ≠ 0)
    (hs : a^6 + b^6 + c^6 + d^6 + e^6 = f^6)
    (hprim : ¬ (a = 0 ∧ b = 0 ∧ c = 0 ∧ d = 0 ∧ e = 0 ∧ f = 0))
    (ha : a^6 = f^6) (hb : b^6 = f^6) (hc : c^6 = f^6) (hd : d^6 = f^6) :
    e^6 ≠ f^6 := by
  obtain ⟨hf, he⟩ := four_matching hs hprim ha hb hc hd
  intro hh
  rw [div_pow, hh, div_self (pow_ne_zero _ hf)] at he
  apply hfour
  linear_combination he

#print axioms four_matching
#print axioms not_all_matching
end Sextic.CubeSupport
