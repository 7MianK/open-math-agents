import Mathlib

/-!
# Four sixth powers at 31

The sixth-power residues are 0, 1, 2, 4, 8, 16. A sum of four such residues
is zero modulo 31 only when all four are zero. The valuation of the sum is
therefore six times the valuation of the common gcd, including when bases
vanish. For positive bases this is six times the minimum valuation.
-/

namespace Sextic.Prime31

def sum4 (a b c d : ℕ) := a^6 + b^6 + c^6 + d^6

def gcd4 (a b c d : ℕ) := (a.gcd b).gcd (c.gcd d)

private def residue (i : Fin 6) := if i.val = 0 then 0 else 2^(i.val - 1)

private theorem residues (a : ℕ) : ∃ i : Fin 6, a^6 % 31 = residue i := by
  have tab : ∀ x : Fin 31, ∃ i : Fin 6, x.val^6 % 31 = residue i := by decide
  obtain ⟨i, hi⟩ := tab ⟨a%31, Nat.mod_lt _ (by decide)⟩
  exact ⟨i, (Nat.pow_mod a 6 31).trans hi⟩

private theorem finite_sum_check :
    ∀ a b c d : Fin 6, (residue a + residue b + residue c + residue d) % 31 = 0 →
      residue a = 0 ∧ residue b = 0 ∧ residue c = 0 ∧ residue d = 0 := by decide

theorem anisotropy {a b c d : ℕ} (hs : 31 ∣ sum4 a b c d) :
    31 ∣ a ∧ 31 ∣ b ∧ 31 ∣ c ∧ 31 ∣ d := by
  obtain ⟨i, hi⟩ := residues a
  obtain ⟨j, hj⟩ := residues b
  obtain ⟨k, hk⟩ := residues c
  obtain ⟨l, hl⟩ := residues d
  have hh : (residue i + residue j + residue k + residue l) % 31 = 0 := by
    rw [← hi, ← hj, ← hk, ← hl]
    calc (a^6 % 31 + b^6 % 31 + c^6 % 31 + d^6 % 31) % 31 =
          (a^6 + b^6 + c^6 + d^6) % 31 := by omega
         _ = 0 := Nat.mod_eq_zero_of_dvd hs
  obtain ⟨h1,h2,h3,h4⟩ := finite_sum_check i j k l hh
  have hprime : Nat.Prime 31 := by decide
  exact ⟨hprime.dvd_of_dvd_pow (Nat.dvd_of_mod_eq_zero (hi.trans h1)),
    hprime.dvd_of_dvd_pow (Nat.dvd_of_mod_eq_zero (hj.trans h2)),
    hprime.dvd_of_dvd_pow (Nat.dvd_of_mod_eq_zero (hk.trans h3)),
    hprime.dvd_of_dvd_pow (Nat.dvd_of_mod_eq_zero (hl.trans h4))⟩

private theorem scaled_sum (g a b c d : ℕ) :
    sum4 (g*a) (g*b) (g*c) (g*d) = g^6 * sum4 a b c d := by
  unfold sum4
  ring

private theorem scaled_gcd (g a b c d : ℕ) :
    gcd4 (g*a) (g*b) (g*c) (g*d) = g * gcd4 a b c d := by
  simp only [gcd4, Nat.gcd_mul_left]

theorem valuation_gcd (a b c d : ℕ) :
    padicValNat 31 (sum4 a b c d) = 6 * padicValNat 31 (gcd4 a b c d) := by
  let : Fact (Nat.Prime 31) := ⟨by decide⟩
  let g := gcd4 a b c d
  by_cases hg : g = 0
  · have hall : a = 0 ∧ b = 0 ∧ c = 0 ∧ d = 0 := by
      simpa only [g, gcd4, Nat.gcd_eq_zero_iff, and_assoc] using hg
    rcases hall with ⟨rfl,rfl,rfl,rfl⟩
    simp [sum4, gcd4]
  have ht1 : g ∣ a.gcd b := Nat.gcd_dvd_left _ _
  have ht2 : g ∣ c.gcd d := Nat.gcd_dvd_right _ _
  obtain ⟨A, ha⟩ := ht1.trans (Nat.gcd_dvd_left a b)
  obtain ⟨B, hb⟩ := ht1.trans (Nat.gcd_dvd_right a b)
  obtain ⟨C, hc⟩ := ht2.trans (Nat.gcd_dvd_left c d)
  obtain ⟨D, hd⟩ := ht2.trans (Nat.gcd_dvd_right c d)
  have heq : g * gcd4 A B C D = g := by
    rw [← scaled_gcd, ← ha, ← hb, ← hc, ← hd]
  have hprim : gcd4 A B C D = 1 :=
    Nat.eq_of_mul_eq_mul_left (Nat.pos_of_ne_zero hg) (by simpa using heq)
  have hunit : ¬31 ∣ sum4 A B C D := by
    intro h
    obtain ⟨hA,hB,hC,hD⟩ := anisotropy h
    have ht : 31 ∣ gcd4 A B C D := Nat.dvd_gcd (Nat.dvd_gcd hA hB) (Nat.dvd_gcd hC hD)
    rw [hprim] at ht
    exact (by decide : ¬31 ∣ 1) ht
  have hsum : sum4 A B C D ≠ 0 := fun h => hunit (h ▸ dvd_zero _)
  change padicValNat 31 (sum4 a b c d) = 6 * padicValNat 31 g
  calc padicValNat 31 (sum4 a b c d) = padicValNat 31 (g^6 * sum4 A B C D) := by
         rw [← scaled_sum, ← ha, ← hb, ← hc, ← hd]
       _ = 6 * padicValNat 31 g := by
         rw [padicValNat.mul (pow_ne_zero _ hg) hsum, padicValNat.pow,
           padicValNat.eq_zero_of_not_dvd hunit, add_zero]

private theorem valuation_gcd_pair {a b : ℕ} (ha : a ≠ 0) (hb : b ≠ 0) :
    padicValNat 31 (a.gcd b) = min (padicValNat 31 a) (padicValNat 31 b) := by
  have hp : Nat.Prime 31 := by decide
  simpa only [Finsupp.inf_apply, Nat.factorization_def _ hp] using
    congrArg (fun f : ℕ →₀ ℕ => f 31) (Nat.factorization_gcd ha hb)

theorem valuation_min {a b c d : ℕ} (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) :
    padicValNat 31 (sum4 a b c d) =
      6 * min (min (padicValNat 31 a) (padicValNat 31 b))
              (min (padicValNat 31 c) (padicValNat 31 d)) := by
  rw [valuation_gcd, gcd4,
    valuation_gcd_pair (Nat.gcd_ne_zero_left ha.ne') (Nat.gcd_ne_zero_left hc.ne'),
    valuation_gcd_pair ha.ne' hb.ne', valuation_gcd_pair hc.ne' hd.ne']

private theorem finite_five_check :
    ∀ a b c d e : Fin 6, (residue a + residue b + residue c + residue d + residue e) % 31 = 0 →
      (residue a = 0 ∧ residue b = 0 ∧ residue c = 0 ∧ residue d = 0 ∧ residue e = 0) ∨
      [residue a, residue b, residue c, residue d, residue e].Perm [1,2,4,8,16] := by
  decide +kernel

theorem five_mod_zero {a b c d e : ℕ} (hs : 31 ∣ sum4 a b c d + e^6) :
    (31 ∣ a ∧ 31 ∣ b ∧ 31 ∣ c ∧ 31 ∣ d ∧ 31 ∣ e) ∨
    [a^6 % 31,b^6 % 31,c^6 % 31,d^6 % 31,e^6 % 31].Perm [1,2,4,8,16] := by
  obtain ⟨i, hi⟩ := residues a
  obtain ⟨j, hj⟩ := residues b
  obtain ⟨k, hk⟩ := residues c
  obtain ⟨l, hl⟩ := residues d
  obtain ⟨m, hm⟩ := residues e
  have hh : (residue i + residue j + residue k + residue l + residue m) % 31 = 0 := by
    rw [← hi, ← hj, ← hk, ← hl, ← hm]
    calc (a^6 % 31 + b^6 % 31 + c^6 % 31 + d^6 % 31 + e^6 % 31) % 31 =
          (a^6 + b^6 + c^6 + d^6 + e^6) % 31 := by omega
         _ = 0 := Nat.mod_eq_zero_of_dvd hs
  rcases finite_five_check i j k l m hh with ⟨h1,h2,h3,h4,h5⟩ | hperm
  · have hp : Nat.Prime 31 := by decide
    exact Or.inl ⟨hp.dvd_of_dvd_pow (Nat.dvd_of_mod_eq_zero (hi.trans h1)),
      hp.dvd_of_dvd_pow (Nat.dvd_of_mod_eq_zero (hj.trans h2)),
      hp.dvd_of_dvd_pow (Nat.dvd_of_mod_eq_zero (hk.trans h3)),
      hp.dvd_of_dvd_pow (Nat.dvd_of_mod_eq_zero (hl.trans h4)),
      hp.dvd_of_dvd_pow (Nat.dvd_of_mod_eq_zero (hm.trans h5))⟩
  · exact Or.inr (by simpa only [hi,hj,hk,hl,hm] using hperm)

theorem rhs_filter {a b c d e f : ℕ} (hs : sum4 a b c d + e^6 = f^6) (hf : 31 ∣ f)
    (hprim : ¬31 ∣ (gcd4 a b c d).gcd e) :
    [a^6 % 31,b^6 % 31,c^6 % 31,d^6 % 31,e^6 % 31].Perm [1,2,4,8,16] := by
  have hsum : 31 ∣ sum4 a b c d + e^6 := by
    rw [hs]
    exact hf.trans (dvd_pow_self _ (by decide : 6 ≠ 0))
  apply (five_mod_zero hsum).resolve_left
  rintro ⟨hA,hB,hC,hD,hE⟩
  exact hprim (Nat.dvd_gcd (Nat.dvd_gcd (Nat.dvd_gcd hA hB) (Nat.dvd_gcd hC hD)) hE)

end Sextic.Prime31
