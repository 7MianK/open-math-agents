import Mathlib

namespace Sextic.FourQuartic

/-- Sixth-power residual of the four-term quartic seed. -/
def residual (f u g v w z : ℤ) : ℤ :=
  f^6 - u^6 - (g*v)^6 - (g*w)^6 - (g*z)^6

/-- Integer polynomial equal to (f²+u²) times the residual divided by g⁴. -/
def obstructionInteger (f u g v w z : ℤ) : ℤ :=
  (v^4+w^4+z^4)*(f^4+f^2*u^2+u^4) -
    g^2*(f^2+u^2)*(v^6+w^6+z^6)

theorem normalization {f u g v w z : ℕ}
    (h4 : f^4 = u^4 + (g*v)^4 + (g*w)^4 + (g*z)^4) :
    (g:ℤ)^4 * obstructionInteger f u g v w z =
      ((f:ℤ)^2+(u:ℤ)^2)*residual f u g v w z := by
  unfold residual obstructionInteger
  zify at h4
  linear_combination -((f:ℤ)^4+(f:ℤ)^2*(u:ℤ)^2+(u:ℤ)^4)*h4

private theorem odd_mod_two {x : ℕ} (h : Odd x) : (x : ZMod 8).val % 2 = 1 := by
  obtain ⟨k,hk⟩ := h
  simp only [ZMod.val_natCast]
  omega

private theorem odd_squares : ∀ a : ZMod 8, a.val % 2 = 1 → a^2 = 1 ∧ a^4 = 1 := by
  decide +kernel

private theorem even_product : ∀ a : ZMod 8, a.val % 2 = 0 → a^2*2 = 0 := by
  decide +kernel

private theorem triple_residue : ∀ a b c : ZMod 8,
    (a.val%2 = 1 ∨ b.val%2 = 1 ∨ c.val%2 = 1) →
    (a^4+b^4+c^4)*3 = 1 ∨ (a^4+b^4+c^4)*3 = 3 ∨ (a^4+b^4+c^4)*3 = 6 := by
  decide +kernel

/-- The integer obstruction has one of three specified residues in ℤ/8ℤ. -/
theorem normalized_residues {f u g v w z : ℕ} (hf : Odd f) (hu : Odd u) (hg : Even g)
    (hpar : Odd v ∨ Odd w ∨ Odd z) :
    let S : ZMod 8 := (obstructionInteger f u g v w z : ℤ)
    (S = 1 ∨ S = 3 ∨ S = 6) ∧ (f:ZMod 8)^2+(u:ZMod 8)^2 = 2 := by
  obtain ⟨hf2, hf4⟩ := odd_squares _ (odd_mod_two hf)
  obtain ⟨hu2, hu4⟩ := odd_squares _ (odd_mod_two hu)
  have hg0 : (g : ZMod 8).val % 2 = 0 := by
    obtain ⟨k,hk⟩ := hg
    simp only [ZMod.val_natCast]
    omega
  have hp : (v : ZMod 8).val % 2 = 1 ∨ (w : ZMod 8).val % 2 = 1 ∨ (z : ZMod 8).val % 2 = 1 :=
    hpar.imp odd_mod_two (Or.imp odd_mod_two odd_mod_two)
  obtain ht := triple_residue _ _ _ hp
  dsimp only
  constructor
  · unfold obstructionInteger
    push_cast
    simpa only [hf2, hf4, hu2, hu4, one_mul, show (1:ZMod 8)+1 = 2 by decide,
      show (2:ZMod 8)+1 = 3 by decide, even_product _ hg0, zero_mul, sub_zero] using ht
  · rw [hf2, hu2]
    decide

private theorem forced_even : ∀ s a q p : ZMod 8, (s = 1 ∨ s = 3 ∨ s = 6) → a = 2 →
    s*q^2 = a*p^2 → 2 ∣ q.val ∧ 2 ∣ p.val := by decide +kernel

/-- A reduced rational square times an integer congruent to 2 cannot be an
integer congruent to 1, 3, or 6 modulo 8. -/
theorem not_scaled_rat_square {s a : ℤ} (hs : (s:ZMod 8) = 1 ∨ (s:ZMod 8) = 3 ∨ (s:ZMod 8) = 6)
    (ha : (a:ZMod 8) = 2) (r : ℚ) : (s:ℚ) ≠ (a:ℚ)*r^2 := by
  intro he
  have hnum : (r.num:ℚ) = r*(r.den:ℚ) :=
    (div_eq_iff (by exact_mod_cast r.den_ne_zero)).mp r.num_div_den
  have habs : (r.num.natAbs:ℚ)^2 = (r.num:ℚ)^2 := by
    simpa only [Int.cast_pow, Int.cast_natCast] using
      congrArg (fun n : ℤ => (n:ℚ)) (Int.natAbs_pow_two r.num)
  have clearQ : (s:ℚ)*(r.den:ℚ)^2 = (a:ℚ)*(r.num.natAbs:ℚ)^2 := by
    rw [he, habs, hnum]
    ring
  have clearZ : s*(r.den:ℤ)^2 = a*(r.num.natAbs:ℤ)^2 := by
    apply (Int.cast_injective (α := ℚ))
    simpa only [Int.cast_mul, Int.cast_pow, Int.cast_natCast] using clearQ
  have hm := congrArg (fun n : ℤ => (n : ZMod 8)) clearZ
  simp only [Int.cast_mul, Int.cast_pow, Int.cast_natCast] at hm
  obtain ⟨hq,hp⟩ := forced_even s a r.den r.num.natAbs hs ha hm
  simp only [ZMod.val_natCast] at hq hp
  have hq' : 2 ∣ r.den := by omega
  have hp' : 2 ∣ r.num.natAbs := by omega
  have hcontra := Nat.eq_one_of_dvd_coprimes r.reduced hp' hq'
  omega

/-- A normalized seed with an odd member among v,w,z cannot have even one
rational square as the entire sixth-power residual. -/
theorem no_rational_square {f u g v w z : ℕ} (hf : Odd f) (hu : Odd u)
    (hg : Even g) (hg0 : 0 < g) (hpar : Odd v ∨ Odd w ∨ Odd z)
    (h4 : f^4 = u^4 + (g*v)^4 + (g*w)^4 + (g*z)^4) (r : ℚ) :
    ((residual f u g v w z : ℤ) : ℚ) ≠ r^2 := by
  intro he
  let s := obstructionInteger f u g v w z
  let a := (f:ℤ)^2+(u:ℤ)^2
  obtain ⟨hs,ha⟩ := normalized_residues hf hu hg hpar
  have haz : (a:ZMod 8) = 2 := by simpa [a] using ha
  apply not_scaled_rat_square (s := s) hs haz (r/(g:ℚ)^2)
  have hid : (g:ℚ)^4*(s:ℚ) = (a:ℚ)*((residual f u g v w z : ℤ):ℚ) := by
    exact_mod_cast normalization h4
  rw [he] at hid
  have hgz : (g:ℚ) ≠ 0 := by positivity
  field_simp [hgz]
  linear_combination hid

/-- Any single rational sixth power is also excluded. -/
theorem no_rational_sixth {f u g v w z : ℕ} (hf : Odd f) (hu : Odd u)
    (hg : Even g) (hg0 : 0 < g) (hpar : Odd v ∨ Odd w ∨ Odd z)
    (h4 : f^4 = u^4 + (g*v)^4 + (g*w)^4 + (g*z)^4) (d : ℚ) :
    ((residual f u g v w z : ℤ) : ℚ) ≠ d^6 := by
  rw [show d^6 = (d^3)^2 by ring]
  exact no_rational_square hf hu hg hg0 hpar h4 (d^3)

/-- The original, subtraction-free statement for arbitrary even positive
seed bases V,W,Z. Their common divisor is normalized inside the proof. -/
theorem no_even_triple_completion {f u V W Z : ℕ} (hf : Odd f) (hu : Odd u)
    (hV : Even V) (hW : Even W) (hZ : Even Z) (hpos : 0 < V)
    (h4 : f^4 = u^4 + V^4 + W^4 + Z^4) (d : ℚ) :
    (f:ℚ)^6 ≠ (u:ℚ)^6 + (V:ℚ)^6 + (W:ℚ)^6 + (Z:ℚ)^6 + d^6 := by
  let g := V.gcd (W.gcd Z)
  let v := V/g
  let w := W/g
  let z := Z/g
  have hgp : 0 < g := Nat.gcd_pos_of_pos_left _ hpos
  have hgV : g ∣ V := Nat.gcd_dvd_left _ _
  have hgW : g ∣ W := (Nat.gcd_dvd_right _ _).trans (Nat.gcd_dvd_left _ _)
  have hgZ : g ∣ Z := (Nat.gcd_dvd_right _ _).trans (Nat.gcd_dvd_right _ _)
  have hg : Even g := even_iff_two_dvd.mpr (Nat.dvd_gcd (even_iff_two_dvd.mp hV)
    (Nat.dvd_gcd (even_iff_two_dvd.mp hW) (even_iff_two_dvd.mp hZ)))
  have hv : g*v = V := Nat.mul_div_cancel' hgV
  have hw : g*w = W := Nat.mul_div_cancel' hgW
  have hz : g*z = Z := Nat.mul_div_cancel' hgZ
  have hp : Odd v ∨ Odd w ∨ Odd z := by
    rcases Nat.even_or_odd v with ev | ov
    · rcases Nat.even_or_odd w with ew | ow
      · rcases Nat.even_or_odd z with ez | oz
        · have h2V : g*2 ∣ V := hv ▸ Nat.mul_dvd_mul_left g (even_iff_two_dvd.mp ev)
          have h2W : g*2 ∣ W := hw ▸ Nat.mul_dvd_mul_left g (even_iff_two_dvd.mp ew)
          have h2Z : g*2 ∣ Z := hz ▸ Nat.mul_dvd_mul_left g (even_iff_two_dvd.mp ez)
          have h2g : g*2 ∣ g := Nat.dvd_gcd h2V (Nat.dvd_gcd h2W h2Z)
          have := Nat.le_of_dvd hgp h2g
          omega
        · exact Or.inr (Or.inr oz)
      · exact Or.inr (Or.inl ow)
    · exact Or.inl ov
  rw [← hv, ← hw, ← hz] at h4
  intro h6
  apply no_rational_sixth hf hu hg hgp hp h4 d
  unfold residual
  push_cast
  rw [← hv, ← hw, ← hz] at h6
  push_cast at h6
  linear_combination h6

private theorem fourth_mod_sixteen (a : ℕ) : a^4 % 16 = a % 2 := by
  have ha : a%2 = (a%16)%2 := by omega
  rw [Nat.pow_mod, ha]
  have hlt : a%16 < 16 := Nat.mod_lt _ (by decide)
  interval_cases a%16 <;> decide

private theorem number_odd_mod_sixteen {f a b c e : ℕ}
    (h4 : f^4 = a^4+b^4+c^4+e^4) : f%2 = a%2+b%2+c%2+e%2 := by
  have hc := (((Nat.mod_modEq (a^4) 16).add (Nat.mod_modEq (b^4) 16)).add
    (Nat.mod_modEq (c^4) 16)).add (Nat.mod_modEq (e^4) 16)
  have hm : (a^4%16+b^4%16+c^4%16+e^4%16)%16 = (a^4+b^4+c^4+e^4)%16 := hc
  rw [← h4, fourth_mod_sixteen, fourth_mod_sixteen, fourth_mod_sixteen,
    fourth_mod_sixteen, fourth_mod_sixteen] at hm
  omega

/-- A positive, unordered four-term quartic identity cannot be completed by
one rational sixth power. The conclusion allows nonprimitive inputs. -/
theorem no_four_seed {f a b c e : ℕ} (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (he : 0 < e)
    (h4 : f^4 = a^4+b^4+c^4+e^4) (d : ℚ) :
    (f:ℚ)^6 ≠ (a:ℚ)^6+(b:ℚ)^6+(c:ℚ)^6+(e:ℚ)^6+d^6 := by
  induction f using Nat.strong_induction_on generalizing a b c e d with
  | h f smaller =>
    intro h6
    have hp := number_odd_mod_sixteen h4
    by_cases hf : f%2=0
    · have hpos : 0 < f := by
        by_contra! hn
        have hf0 : f = 0 := by omega
        have hap : 0 < a^4 := by positivity
        simp only [hf0, Nat.zero_pow (by decide : 0 < 4)] at h4
        omega
      obtain ⟨F, rfl⟩ : 2 ∣ f := by omega
      obtain ⟨A, rfl⟩ : 2 ∣ a := by omega
      obtain ⟨B, rfl⟩ : 2 ∣ b := by omega
      obtain ⟨C, rfl⟩ : 2 ∣ c := by omega
      obtain ⟨E, rfl⟩ : 2 ∣ e := by omega
      have h4' : F^4 = A^4+B^4+C^4+E^4 := by
        ring_nf at h4 ⊢
        omega
      apply smaller F (by omega) (by omega : 0 < A) (by omega : 0 < B)
        (by omega : 0 < C) (by omega : 0 < E) h4' (d/2)
      push_cast at h6
      linear_combination (1/64:ℚ)*h6
    · have hfo : Odd f := Nat.odd_iff.mpr (by omega)
      have cases : (Odd a ∧ Even b ∧ Even c ∧ Even e) ∨
          (Odd b ∧ Even a ∧ Even c ∧ Even e) ∨
          (Odd c ∧ Even a ∧ Even b ∧ Even e) ∨
          (Odd e ∧ Even a ∧ Even b ∧ Even c) := by
        simp only [Nat.odd_iff, Nat.even_iff]
        omega
      rcases cases with ⟨hao,hbe,hce,hee⟩ | ⟨hbo,hae,hce,hee⟩ |
        ⟨hco,hae,hbe,hee⟩ | ⟨heo,hae,hbe,hce⟩
      · exact no_even_triple_completion hfo hao hbe hce hee hb h4 d h6
      · apply no_even_triple_completion hfo hbo hae hce hee ha _ d
        · simpa only [add_assoc, add_comm, add_left_comm] using h6
        · simpa only [add_assoc, add_comm, add_left_comm] using h4
      · apply no_even_triple_completion hfo hco hae hbe hee ha _ d
        · simpa only [add_assoc, add_comm, add_left_comm] using h6
        · simpa only [add_assoc, add_comm, add_left_comm] using h4
      · apply no_even_triple_completion hfo heo hae hbe hce ha _ d
        · simpa only [add_assoc, add_comm, add_left_comm] using h6
        · simpa only [add_assoc, add_comm, add_left_comm] using h4

end Sextic.FourQuartic

#print axioms Sextic.FourQuartic.no_four_seed
