import OMAReductions.R_InvariantSubspaceProblem_Invariant_subspace_problem_R2

/-!
Finite-prefix consistency for a fixed-width Hankel system, using stabilization
of descending subspaces in a finite-dimensional coefficient space.
-/

open scoped BigOperators

-- Credit: @7MianK
-- Finite-dimensional descending chains of prefix solution spaces stabilize.
theorem OMA.solution : OMA.R_InvariantSubspaceProblem_Invariant_subspace_problem_R2.H2 := by
  intro m d h
  let S : ℕ → Submodule ℂ (Fin (d + 1) → ℂ) := fun N =>
    { carrier := {c | ∀ n < N, ∑ j : Fin (d + 1), c j * m (n + j.val) = 0}
      zero_mem' := by simp
      add_mem' := by
        intro x y hx hy n hn
        simp only [Pi.add_apply, add_mul, Finset.sum_add_distrib]
        rw [hx n hn, hy n hn, zero_add]
      smul_mem' := by
        intro a x hx n hn
        simp only [Pi.smul_apply, smul_eq_mul, mul_assoc, ← Finset.mul_sum]
        rw [hx n hn, mul_zero] }
  let F : ℕ →o (Submodule ℂ (Fin (d + 1) → ℂ))ᵒᵈ :=
    { toFun := S
      monotone' := by
        intro a b hab c hc n hn
        exact hc n (lt_of_lt_of_le hn hab) }
  obtain ⟨N, hN⟩ := IsArtinian.monotone_stabilizes F
  obtain ⟨c, hc, hmem⟩ := h N
  refine ⟨c, hc, fun n => ?_⟩
  have heq : S N = S (max N (n + 1)) := hN _ (le_max_left _ _)
  have hfull : c ∈ S (max N (n + 1)) := by
    rw [← heq]
    exact hmem
  exact hfull n (lt_of_lt_of_le (Nat.lt_succ_self n) (le_max_right _ _))
