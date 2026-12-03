import Mathlib

namespace Sextic.ModEight

private theorem parity_table :
    ∀ n t x y : ZMod 8, (n = 3 ∨ n = 6) → n * t^2 = x^2 + y^2 →
      2 ∣ t.val ∧ 2 ∣ x.val ∧ 2 ∣ y.val := by
  decide +kernel

/-- Clearing a positive denominator cannot make an integer congruent to
3 or 6 modulo 8 a sum of two squares. -/
theorem not_sum_two_squares {N : ℕ} (hN : N % 8 = 3 ∨ N % 8 = 6)
    (x y t : ℕ) (ht : 0 < t) : N * t ^ 2 ≠ x ^ 2 + y ^ 2 := by
  have hr : (N : ZMod 8) = 3 ∨ (N : ZMod 8) = 6 := by
    rcases hN with h | h
    · exact Or.inl (ZMod.val_injective 8 (by norm_num [ZMod.val_natCast, ZMod.val_ofNat]; exact h))
    · exact Or.inr (ZMod.val_injective 8 (by norm_num [ZMod.val_natCast, ZMod.val_ofNat]; exact h))
  induction t using Nat.strong_induction_on generalizing x y with
  | h t smaller =>
    intro he
    have hm := congrArg (fun k : ℕ => (k : ZMod 8)) he
    push_cast at hm
    obtain ⟨hT, hX, hY⟩ := parity_table N t x y hr hm
    simp only [ZMod.val_natCast] at hT hX hY
    have ht' : 2 ∣ t := by omega
    have hx' : 2 ∣ x := by omega
    have hy' : 2 ∣ y := by omega
    obtain ⟨T, rfl⟩ := ht'
    obtain ⟨X, rfl⟩ := hx'
    obtain ⟨Y, rfl⟩ := hy'
    apply smaller T (by omega) X Y (by omega)
    ring_nf at he ⊢
    omega

/-- The same obstruction with an additional multiple of 8 on the right. -/
theorem not_shifted_sum_two_squares {M C : ℕ} (hM : M % 8 = 3 ∨ M % 8 = 6)
    (hC : C % 8 = 0) (x y t : ℕ) (ht : 0 < t) :
    M * t^2 ≠ C * t^2 + (x^2 + y^2) := by
  intro h
  have hle : C ≤ M := by
    apply Nat.le_of_mul_le_mul_right (c := t^2) _ (by positivity)
    omega
  have hN : (M - C) % 8 = 3 ∨ (M - C) % 8 = 6 := by omega
  apply not_sum_two_squares hN x y t ht
  rw [Nat.sub_mul]
  omega

/-- Natural numbers in the two forbidden classes have no representation by
two rational squares, allowing arbitrary signs and denominators. -/
theorem not_sum_two_rat_squares {N : ℕ} (hN : N % 8 = 3 ∨ N % 8 = 6)
    (x y : ℚ) : (N : ℚ) ≠ x^2 + y^2 := by
  intro he
  let u : ℤ := x.num * y.den
  let v : ℤ := y.num * x.den
  have hx : (x.num : ℚ) = x * (x.den : ℚ) :=
    (div_eq_iff (by exact_mod_cast x.den_ne_zero)).mp x.num_div_den
  have hy : (y.num : ℚ) = y * (y.den : ℚ) :=
    (div_eq_iff (by exact_mod_cast y.den_ne_zero)).mp y.num_div_den
  have habs (z : ℤ) : (z.natAbs : ℚ)^2 = (z : ℚ)^2 := by
    simpa only [Int.cast_pow, Int.cast_natCast] using
      congrArg (fun h : ℤ => (h : ℚ)) (Int.natAbs_pow_two z)
  have hcleared : (N : ℚ) * ((x.den : ℚ) * y.den)^2 =
      (u.natAbs : ℚ)^2 + (v.natAbs : ℚ)^2 := by
    rw [habs, habs]
    dsimp only [u, v]
    push_cast
    rw [hx, hy, he]
    ring
  apply not_sum_two_squares hN u.natAbs v.natAbs (x.den * y.den)
    (Nat.mul_pos x.den_pos y.den_pos)
  exact_mod_cast hcleared

/-- The same rational obstruction for a signed integer target. -/
theorem not_sum_two_rat_squares_int {N : ℤ} (hN : N % 8 = 3 ∨ N % 8 = 6)
    (x y : ℚ) : (N : ℚ) ≠ x^2 + y^2 := by
  by_cases hn : 0 ≤ N
  · lift N to ℕ using hn
    have h : N % 8 = 3 ∨ N % 8 = 6 := by exact_mod_cast hN
    exact_mod_cast not_sum_two_rat_squares h x y
  · have hneg : (N : ℚ) < 0 := by exact_mod_cast (lt_of_not_ge hn)
    nlinarith [sq_nonneg x, sq_nonneg y]

end Sextic.ModEight
