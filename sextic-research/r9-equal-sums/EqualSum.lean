import Mathlib

namespace EqualSum

set_option maxRecDepth 100000 in
set_option maxHeartbeats 0 in
theorem normalized23 : ∀ y z : ZMod 23, 1+y^6+z^6+(1+y+z)^6 ≠ 0 := by decide +kernel

set_option maxRecDepth 100000 in
set_option maxHeartbeats 0 in
theorem normalized43 : ∀ y z : ZMod 43, 1+y^6+z^6+(1+y+z)^6 ≠ 0 := by decide +kernel

private theorem vanishing_first {K : Type*} [Field K]
    (ht : ∀ y z : K, 1+y^6+z^6+(1+y+z)^6 ≠ 0)
    {a b c d : K} (hl : a+b+c+d=0) (hs : a^6+b^6+c^6+d^6=0) : a=0 := by
  by_contra ha
  apply ht (b/a) (c/a)
  have hd : d = -(a+b+c) := by linear_combination hl
  rw [hd] at hs
  field_simp
  linear_combination hs

theorem vanishing {K : Type*} [Field K]
    (ht : ∀ y z : K, 1+y^6+z^6+(1+y+z)^6 ≠ 0)
    {a b c d : K} (hl : a+b+c+d=0) (hs : a^6+b^6+c^6+d^6=0) :
    a=0 ∧ b=0 ∧ c=0 ∧ d=0 := by
  exact ⟨vanishing_first ht hl hs,
    vanishing_first (b:=a) (c:=c) (d:=d) ht (by linear_combination hl) (by linear_combination hs),
    vanishing_first (b:=a) (c:=b) (d:=d) ht (by linear_combination hl) (by linear_combination hs),
    vanishing_first (b:=a) (c:=b) (d:=c) ht (by linear_combination hl) (by linear_combination hs)⟩

theorem divides_four {p : ℕ} [Fact (Nat.Prime p)]
    (ht : ∀ y z : ZMod p, 1+y^6+z^6+(1+y+z)^6 ≠ 0)
    {a b c d : ℕ} (hl : a+b=c+d) (hs : p ∣ a^6+b^6+c^6+d^6) :
    p∣a ∧ p∣b ∧ p∣c ∧ p∣d := by
  have H : (a : ZMod p) + b = c + d := by
    simpa only [Nat.cast_add] using congrArg (fun n : ℕ => (n : ZMod p)) hl
  have S : (a : ZMod p)^6+b^6+c^6+d^6 = 0 := by
    exact_mod_cast (ZMod.natCast_eq_zero_iff _ _).mpr hs
  obtain ⟨h1,h2,h3,h4⟩ := vanishing ht (a:=(a : ZMod p)) (b:=(b : ZMod p))
    (c:=-(c : ZMod p)) (d:=-(d : ZMod p)) (by linear_combination H) (by linear_combination S)
  simp only [neg_eq_zero] at h3 h4
  exact ⟨(ZMod.natCast_eq_zero_iff _ _).mp h1, (ZMod.natCast_eq_zero_iff _ _).mp h2,
    (ZMod.natCast_eq_zero_iff _ _).mp h3, (ZMod.natCast_eq_zero_iff _ _).mp h4⟩

def gcd4 (a b c d : ℕ) := (a.gcd b).gcd (c.gcd d)

private theorem scaled_gcd (g a b c d : ℕ) :
    gcd4 (g*a) (g*b) (g*c) (g*d) = g * gcd4 a b c d := by
  simp only [gcd4, Nat.gcd_mul_left]

theorem valuation {p : ℕ} [Fact (Nat.Prime p)]
    (ht : ∀ y z : ZMod p, 1+y^6+z^6+(1+y+z)^6 ≠ 0)
    {a b c d : ℕ} (hl : a+b=c+d) :
    padicValNat p (a^6+b^6+c^6+d^6) = 6 * padicValNat p (gcd4 a b c d) := by
  let g := gcd4 a b c d
  by_cases hg : g = 0
  · have hall : a = 0 ∧ b = 0 ∧ c = 0 ∧ d = 0 := by
      simpa only [g, gcd4, Nat.gcd_eq_zero_iff, and_assoc] using hg
    rcases hall with ⟨rfl,rfl,rfl,rfl⟩
    simp [gcd4]
  have hg1 : g ∣ a.gcd b := Nat.gcd_dvd_left _ _
  have hg2 : g ∣ c.gcd d := Nat.gcd_dvd_right _ _
  obtain ⟨A, ha⟩ := hg1.trans (Nat.gcd_dvd_left a b)
  obtain ⟨B, hb⟩ := hg1.trans (Nat.gcd_dvd_right a b)
  obtain ⟨C, hc⟩ := hg2.trans (Nat.gcd_dvd_left c d)
  obtain ⟨D, hd⟩ := hg2.trans (Nat.gcd_dvd_right c d)
  have hscaled : g * gcd4 A B C D = g := by
    rw [← scaled_gcd, ← ha, ← hb, ← hc, ← hd]
  have hprim : gcd4 A B C D = 1 :=
    Nat.eq_of_mul_eq_mul_left (Nat.pos_of_ne_zero hg) (by simpa using hscaled)
  have hlinear : A+B=C+D := by
    apply Nat.eq_of_mul_eq_mul_left (Nat.pos_of_ne_zero hg)
    simpa only [Nat.mul_add, ← ha, ← hb, ← hc, ← hd] using hl
  have hunit : ¬ p ∣ A^6+B^6+C^6+D^6 := by
    intro hh
    obtain ⟨ha',hb',hc',hd'⟩ := divides_four ht hlinear hh
    have hp : p ∣ gcd4 A B C D := Nat.dvd_gcd (Nat.dvd_gcd ha' hb') (Nat.dvd_gcd hc' hd')
    rw [hprim] at hp
    exact (Fact.out : Nat.Prime p).not_dvd_one hp
  have hsum : A^6+B^6+C^6+D^6 ≠ 0 := fun hh => hunit (hh ▸ dvd_zero _)
  have hfactor : a^6+b^6+c^6+d^6 = g^6*(A^6+B^6+C^6+D^6) := by
    rw [ha,hb,hc,hd]
    ring
  rw [hfactor, padicValNat.mul (pow_ne_zero _ hg) hsum, padicValNat.pow,
    padicValNat.eq_zero_of_not_dvd hunit, add_zero]

theorem valuation23 {a b c d : ℕ} (hl : a+b=c+d) :
    padicValNat 23 (a^6+b^6+c^6+d^6) = 6 * padicValNat 23 (gcd4 a b c d) := by
  let : Fact (Nat.Prime 23) := ⟨by decide⟩
  exact valuation normalized23 hl

theorem valuation43 {a b c d : ℕ} (hl : a+b=c+d) :
    padicValNat 43 (a^6+b^6+c^6+d^6) = 6 * padicValNat 43 (gcd4 a b c d) := by
  let : Fact (Nat.Prime 43) := ⟨by decide⟩
  exact valuation normalized43 hl

end EqualSum
