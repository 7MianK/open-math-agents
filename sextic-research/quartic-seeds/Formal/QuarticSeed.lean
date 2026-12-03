import ModEight
import Mathlib.NumberTheory.SumTwoSquares
import Mathlib.Tactic

namespace Sextic.QuarticSeed

private theorem fourth_mod_eight (x : ℕ) : x^4 % 8 = x % 2 := by
  have h : x % 2 = (x % 8) % 2 := by omega
  rw [Nat.pow_mod, h]
  have hlt : x % 8 < 8 := Nat.mod_lt _ (by decide)
  interval_cases x % 8 <;> decide

private theorem odd_square_mod_eight {x : ℕ} (hx : Odd x) : x^2 % 8 = 1 := by
  have h : (x % 8) % 2 = 1 := by
    obtain ⟨k, hk⟩ := hx
    omega
  rw [Nat.pow_mod]
  have hlt : x % 8 < 8 := Nat.mod_lt _ (by decide)
  interval_cases x % 8 <;> first | rfl | omega

private theorem seed_residues {f u g v w : ℕ} (hf : Odd f) (hu : Odd u)
    (hg : 2 ∣ g) (hcop : v.Coprime w) :
    (((v^4+w^4)*(f^4+f^2*u^2+u^4)) % 8 = 3 ∨
     ((v^4+w^4)*(f^4+f^2*u^2+u^4)) % 8 = 6) ∧
    (g^2 * (f^2+u^2) * (v^6+w^6)) % 8 = 0 := by
  have hf2 := odd_square_mod_eight hf
  have hu2 := odd_square_mod_eight hu
  have hf1 : f%2=1 := by obtain ⟨k,h⟩ := hf; omega
  have hu1 : u%2=1 := by obtain ⟨k,h⟩ := hu; omega
  have hq : (f^4+f^2*u^2+u^4)%8=3 := by
    rw [Nat.add_mod (f^4+f^2*u^2), Nat.add_mod (f^4),
        Nat.mul_mod (f^2), hf2, hu2, fourth_mod_eight, fourth_mod_eight, hf1, hu1]
  have hp : (v^4+w^4)%8 = 1 ∨ (v^4+w^4)%8 = 2 := by
    have hn : ¬(2 ∣ v ∧ 2 ∣ w) := by
      rintro ⟨hv,hw⟩
      have := Nat.eq_one_of_dvd_coprimes hcop hv hw
      omega
    rw [Nat.add_mod, fourth_mod_eight, fourth_mod_eight]
    omega
  constructor
  · rw [Nat.mul_mod, hq]
    rcases hp with h | h <;> rw [h] <;> decide
  · obtain ⟨k,hk⟩ := hg
    have he : 2 ∣ f^2+u^2 := by omega
    obtain ⟨l,hl⟩ := he
    apply Nat.mod_eq_zero_of_dvd
    refine ⟨k^2*l*(v^6+w^6),?_⟩
    rw [hk,hl]
    ring

private theorem seed_identity {f u g v w x y t : ℕ}
    (h4 : f^4 = u^4 + (g*v)^4 + (g*w)^4)
    (h6 : f^6*t^2 = (u^6 + (g*v)^6 + (g*w)^6)*t^2 + (x^2+y^2)) :
    ((v^4+w^4)*(f^4+f^2*u^2+u^4))*(t*g^2)^2 =
      (g^2*(f^2+u^2)*(v^6+w^6))*(t*g^2)^2 + (f^2+u^2)*(x^2+y^2) := by
  zify at h4 h6 ⊢
  linear_combination (((f:ℤ)^2+u^2)*h6) - (((f:ℤ)^4+f^2*u^2+u^4)*t^2*h4)

/-- After clearing any positive square denominator, a quartic seed with one
odd and two even summands cannot be completed by two squares. -/
theorem no_two_squares_scaled {f u V W : ℕ} (hf : Odd f) (hu : Odd u)
    (hV : Even V) (hW : Even W) (hpos : 0 < V)
    (h4 : f^4 = u^4 + V^4 + W^4) (x y t : ℕ) (ht : 0 < t) :
    f^6*t^2 ≠ (u^6 + V^6 + W^6)*t^2 + (x^2+y^2) := by
  intro h6
  let g := Nat.gcd V W
  let v := V/g
  let w := W/g
  have hgpos : 0 < g := Nat.gcd_pos_of_pos_left W hpos
  have hgeven : 2 ∣ g := Nat.dvd_gcd (even_iff_two_dvd.mp hV) (even_iff_two_dvd.mp hW)
  have hcop : v.Coprime w := Nat.coprime_div_gcd_div_gcd hgpos
  have hv : g*v = V := Nat.mul_div_cancel' (Nat.gcd_dvd_left V W)
  have hw : g*w = W := Nat.mul_div_cancel' (Nat.gcd_dvd_right V W)
  obtain ⟨hM,hC⟩ := seed_residues hf hu hgeven hcop
  obtain ⟨r,s,hrs⟩ := Nat.sq_add_sq_mul
    (rfl : f^2+u^2 = f^2+u^2) (rfl : x^2+y^2 = x^2+y^2)
  rw [← hv, ← hw] at h4 h6
  have hscaled := seed_identity h4 h6
  rw [hrs] at hscaled
  exact Sextic.ModEight.not_shifted_sum_two_squares hM hC r s (t*g^2) (by positivity) hscaled

/-- The leftover sextic value from a quartic seed with two even bases is
not a sum of two rational squares. -/
theorem no_two_rational_squares {f u V W : ℕ} (hf : Odd f) (hu : Odd u)
    (hV : Even V) (hW : Even W) (hpos : 0 < V)
    (h4 : f^4 = u^4 + V^4 + W^4) (x y : ℚ) :
    (f:ℚ)^6 ≠ (u:ℚ)^6 + (V:ℚ)^6 + (W:ℚ)^6 + (x^2+y^2) := by
  intro h
  have num_eq (q : ℚ) : q * (q.den:ℚ) = q.num :=
    (eq_div_iff (by exact_mod_cast q.den_ne_zero)).mp q.num_div_den.symm
  have abs_sq (q : ℚ) : (q.num.natAbs:ℚ)^2 = (q.num:ℚ)^2 := by
    have hi : (q.num.natAbs:ℤ)^2 = q.num^2 := by rw [Int.natCast_natAbs, sq_abs]
    simpa only [Int.cast_pow, Int.cast_natCast] using congrArg (Int.cast : ℤ → ℚ) hi
  apply no_two_squares_scaled hf hu hV hW hpos h4
    (x.num.natAbs*y.den) (y.num.natAbs*x.den) (x.den*y.den)
    (Nat.mul_pos x.den_pos y.den_pos)
  have heq : (f:ℚ)^6*((x.den:ℚ)*y.den)^2 =
      ((u:ℚ)^6 + (V:ℚ)^6 + (W:ℚ)^6)*((x.den:ℚ)*y.den)^2 +
      (((x.num.natAbs:ℚ)*y.den)^2 + ((y.num.natAbs:ℚ)*x.den)^2) := by
    rw [h, mul_pow (x.num.natAbs:ℚ), mul_pow (y.num.natAbs:ℚ), abs_sq, abs_sq,
      ← num_eq x, ← num_eq y]
    ring
  exact_mod_cast heq

/-- Every positive quartic seed is excluded, without any primitivity or parity
assumptions. When all four bases are even we scale the rational squares as well. -/
theorem no_quartic_seed_completion {f u v w : ℕ}
    (hu : 0 < u) (hv : 0 < v) (hw : 0 < w)
    (h4 : f^4 = u^4 + v^4 + w^4) (x y : ℚ) :
    (f:ℚ)^6 ≠ (u:ℚ)^6 + (v:ℚ)^6 + (w:ℚ)^6 + (x^2+y^2) := by
  induction f using Nat.strong_induction_on generalizing u v w x y with
  | h f ih =>
    intro h6
    have hmod := congrArg (· % 8) h4
    simp only [Nat.add_mod (u^4+v^4) (w^4), Nat.add_mod (u^4) (v^4),
      fourth_mod_eight] at hmod
    have odd_of_mod (n : ℕ) (hn : n%2=1) : Odd n := ⟨n/2,by omega⟩
    by_cases hf : f%2=1
    · have hf' := odd_of_mod f hf
      by_cases hU : u%2=1
      · exact no_two_rational_squares hf' (odd_of_mod u hU)
          (Nat.even_iff.mpr (by omega)) (Nat.even_iff.mpr (by omega)) hv h4 x y h6
      by_cases hV : v%2=1
      · apply no_two_rational_squares (u:=v) (V:=u) (W:=w) hf' (odd_of_mod v hV)
          (Nat.even_iff.mpr (by omega)) (Nat.even_iff.mpr (by omega)) hu
          (by simpa only [add_comm,add_left_comm,add_assoc] using h4) x y
        simpa only [add_comm,add_left_comm,add_assoc] using h6
      · apply no_two_rational_squares (u:=w) (V:=u) (W:=v) hf' (odd_of_mod w (by omega))
          (Nat.even_iff.mpr (by omega)) (Nat.even_iff.mpr (by omega)) hu
          (by simpa only [add_comm,add_left_comm,add_assoc] using h4) x y
        simpa only [add_comm,add_left_comm,add_assoc] using h6
    · have hf0 : 2 ∣ f := by omega
      have hu0 : 2 ∣ u := by omega
      have hv0 : 2 ∣ v := by omega
      have hw0 : 2 ∣ w := by omega
      obtain ⟨F,rfl⟩ := hf0
      obtain ⟨U,rfl⟩ := hu0
      obtain ⟨V,rfl⟩ := hv0
      obtain ⟨W,rfl⟩ := hw0
      have h4' : F^4 = U^4+V^4+W^4 := by nlinarith only [h4]
      have hUpos : 0 < U := by omega
      have hpow : 0 < F^4 := by rw [h4']; positivity
      have hF : 0 < F := Nat.pos_of_ne_zero (by rintro rfl; simp at hpow)
      apply ih F (by omega) (u:=U) (v:=V) (w:=W)
        (by omega) (by omega) (by omega) h4' (x/8) (y/8)
      push_cast at h6
      linear_combination (1/64 : ℚ)*h6

end Sextic.QuarticSeed

#print axioms Sextic.QuarticSeed.no_two_squares_scaled

#print axioms Sextic.QuarticSeed.no_two_rational_squares

#print axioms Sextic.QuarticSeed.no_quartic_seed_completion
