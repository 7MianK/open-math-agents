import QuarticSeed
import FourQuartic
import Mathlib.NumberTheory.FLT.Four
import Mathlib.Tactic

namespace Sextic.QuarticSubset

private theorem five_entries {l : List ℕ} (hl : l.length = 5) :
    ∃ a b c d e, l = [a,b,c,d,e] := by
  obtain ⟨a, l₁, h₁, hl₁⟩ := List.length_eq_succ_iff.mp hl
  obtain ⟨b, l₂, h₂, hl₂⟩ := List.length_eq_succ_iff.mp hl₁
  obtain ⟨c, l₃, h₃, hl₃⟩ := List.length_eq_succ_iff.mp hl₂
  obtain ⟨d, l₄, h₄, hl₄⟩ := List.length_eq_succ_iff.mp hl₃
  obtain ⟨e, l₅, h₅, hl₅⟩ := List.length_eq_succ_iff.mp hl₄
  exact ⟨a,b,c,d,e,by simp_all⟩

/-- When all five entries are used, each fourth power is strictly smaller
than the total. Multiplying it by its own square gives a strict bound. -/
private theorem not_all_five {a b c d e f : ℕ}
    (ha : 0<a) (hb : 0<b) (hc : 0<c) (hd : 0<d) (he : 0<e)
    (h6 : a^6+b^6+c^6+d^6+e^6=f^6) :
    a^4+b^4+c^4+d^4+e^4 ≠ f^4 := by
  intro h4
  have per_term (x : ℕ) (hx : 0<x) (hlt : x^4<f^4) : x^6 < f^2*x^4 := by
    have hxf : x<f := by
      by_contra! h
      exact (not_lt_of_ge (Nat.pow_le_pow_left h 4)) hlt
    calc x^6 = x^2*x^4 := by ring
         _ < f^2*x^4 := Nat.mul_lt_mul_of_pos_right
           (Nat.pow_lt_pow_left hxf (by decide : 2 ≠ 0)) (pow_pos hx 4)
  have pa := pow_pos ha 4
  have pb := pow_pos hb 4
  have pc := pow_pos hc 4
  have pd := pow_pos hd 4
  have pe := pow_pos he 4
  have ba := per_term a ha (by omega)
  have bb := per_term b hb (by omega)
  have bc := per_term c hc (by omega)
  have bd := per_term d hd (by omega)
  have be := per_term e he (by omega)
  have total := congrArg (f^2 * ·) h4
  nlinarith only [ba,bb,bc,bd,be,h6,total]

private theorem no_prefix {a b c d e f : ℕ}
    (ha : 0<a) (hb : 0<b) (hc : 0<c) (hd : 0<d) (he : 0<e)
    (h6 : a^6+b^6+c^6+d^6+e^6=f^6)
    {k : ℕ} (hk : k ≤ 5) :
    (([a,b,c,d,e].take k).map (·^4)).sum ≠ f^4 := by
  have haf : a < f := by
    have hlt : a^6 < f^6 := by have := pow_pos hb 6; omega
    by_contra! h
    exact (not_lt_of_ge (Nat.pow_le_pow_left h 6)) hlt
  intro h
  interval_cases k <;>
    simp only [List.take, List.map_cons, List.map_nil, List.sum_cons, List.sum_nil,
      add_zero, ← add_assoc] at h
  · exact (pow_pos (lt_trans ha haf) 4).ne h
  · exact (Nat.pow_lt_pow_left haf (by decide : 4 ≠ 0)).ne h
  · exact fermatLastTheoremFour a b f ha.ne' hb.ne' (lt_trans ha haf).ne' h
  · apply Sextic.QuarticSeed.no_quartic_seed_completion ha hb hc h.symm
        ((d:ℚ)^3) ((e:ℚ)^3)
    norm_cast
    nlinarith only [h6]
  · apply Sextic.FourQuartic.no_four_seed ha hb hc hd h.symm (e:ℚ)
    exact_mod_cast h6.symm
  · exact not_all_five ha hb hc hd he h6 h

/-- No choice of indexed entries from a positive five-term sextic identity
can have fourth powers summing to the fourth power of the right-hand base.
Sublist selection includes the empty and full lists and allows repeated bases. -/
theorem no_quartic_sublist {bases chosen : List ℕ} {f : ℕ}
    (length_five : bases.length = 5)
    (positive : ∀ a ∈ bases, 0 < a)
    (sextic : (bases.map (·^6)).sum = f^6)
    (subset : chosen.Sublist bases) :
    (chosen.map (·^4)).sum ≠ f^4 := by
  obtain ⟨rest, perm⟩ := subset.exists_perm_append
  have len : (chosen ++ rest).length = 5 := perm.length_eq.symm.trans length_five
  obtain ⟨a,b,c,d,e,entries⟩ := five_entries len
  have pos : ∀ n ∈ [a,b,c,d,e], 0 < n := by
    intro n hn
    exact positive n (perm.mem_iff.mpr (entries ▸ hn))
  have h6 : a^6+b^6+c^6+d^6+e^6 = f^6 := by
    have h := ((perm.map (·^6)).sum_eq).symm.trans sextic
    simpa only [entries, List.map_cons, List.map_nil, List.sum_cons,
      List.sum_nil, add_zero, ← add_assoc] using h
  have htake : [a,b,c,d,e].take chosen.length = chosen := by
    rw [← entries]
    simp
  have bound : chosen.length ≤ 5 := subset.length_le.trans_eq length_five
  rw [← htake]
  exact no_prefix (pos a (by simp)) (pos b (by simp)) (pos c (by simp))
    (pos d (by simp)) (pos e (by simp)) h6 bound

end Sextic.QuarticSubset

#print axioms Sextic.QuarticSubset.no_quartic_sublist
