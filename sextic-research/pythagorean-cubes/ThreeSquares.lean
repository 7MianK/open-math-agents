import Mathlib.NumberTheory.SumTwoSquares
import Mathlib.Tactic

namespace Sextic

/-- A sum of two natural squares has even 3-adic valuation, including the zero sum. -/
theorem even_three_valuation_sum_squares (x y : ℕ) :
    Even (padicValNat 3 (x^2 + y^2)) := by
  by_cases hz : x^2 + y^2 = 0
  · rw [hz, padicValNat_zero_right]
    exact Even.zero
  by_cases hdiv : 3 ∣ x^2 + y^2
  · exact Nat.eq_sq_add_sq_iff.mp ⟨x, y, rfl⟩ 3
      (Nat.mem_primeFactors.mpr ⟨Nat.prime_three, hdiv, hz⟩) rfl
  · rw [padicValNat.eq_zero_of_not_dvd hdiv]
    exact Even.zero

/-- In a five-to-one sextic identity the right-hand square cannot be the sum
of the squares of three positive summand bases. The other two bases may be zero. -/
theorem no_three_squares_in_sextic {a b c d e f : ℕ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c)
    (hsextic : a^6 + b^6 + c^6 + d^6 + e^6 = f^6) :
    f^2 ≠ a^2 + b^2 + c^2 := by
  intro hsquares
  have hcubes : (a^2 + b^2 + c^2)^3 = f^6 := by rw [← hsquares]; ring
  have hproduct : (d^3)^2 + (e^3)^2 =
      3 * (a^2 + b^2) * (b^2 + c^2) * (c^2 + a^2) := by
    nlinarith only [hcubes, hsextic]
  let : Fact (Nat.Prime 3) := ⟨Nat.prime_three⟩
  have hval := congrArg (padicValNat 3) hproduct
  repeat rw [padicValNat.mul (by positivity) (by positivity)] at hval
  rw [padicValNat.self (by decide : 1 < 3)] at hval
  obtain ⟨k, hk⟩ := even_three_valuation_sum_squares (d^3) (e^3)
  obtain ⟨l, hl⟩ := even_three_valuation_sum_squares a b
  obtain ⟨m, hm⟩ := even_three_valuation_sum_squares b c
  obtain ⟨n, hn⟩ := even_three_valuation_sum_squares c a
  omega

end Sextic

#print axioms Sextic.no_three_squares_in_sextic
