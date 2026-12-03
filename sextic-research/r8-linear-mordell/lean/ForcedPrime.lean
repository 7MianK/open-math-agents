import Mathlib.Tactic
import Mathlib.FieldTheory.Finite.Basic
import Mathlib.NumberTheory.Padics.PadicVal.Basic

namespace Sextic.ForcedPrime

private instance : Fact (Nat.Prime 223) := ⟨by norm_num⟩

/-- A sixth power over 𝔽₂₂₃ satisfies X³⁸ = X, including at zero. -/
private theorem sixth_power_test (a : ZMod 223) : (a^6)^38 = a^6 := by
  by_cases ha : a = 0
  · simp [ha]
  · have h := ZMod.pow_card_sub_one_eq_one ha
    calc
      (a^6)^38 = a^222 * a^6 := by ring
      _ = a^6 := by rw [h, one_mul]

set_option maxRecDepth 4096 in
/-- The only exhaustive calculation has 223 entries. -/
private theorem affine_table : ∀ a : ZMod 223, (-a^6-1)^38 ≠ -a^6-1 := by
  decide +kernel

private theorem last_zero (a b c : ZMod 223) (h : a^6+b^6+c^6=0) : c=0 := by
  by_contra hc
  have hbc : (b/c)^6 = -(a/c)^6-1 := by
    field_simp [hc]
    linear_combination h
  exact affine_table (a/c) (hbc ▸ sixth_power_test (b/c))

/-- The diagonal sextic in three variables has no projective point over 𝔽₂₂₃. -/
theorem three_zero_mod (a b c : ZMod 223) (h : a^6+b^6+c^6=0) :
    a=0 ∧ b=0 ∧ c=0 := by
  exact ⟨last_zero b c a (by linear_combination h), last_zero a c b (by linear_combination h),
    last_zero a b c h⟩

theorem three_divisible {x y z : ℕ} (h : 223 ∣ x^6+y^6+z^6) :
    223 ∣ x ∧ 223 ∣ y ∧ 223 ∣ z := by
  have hz := (ZMod.natCast_eq_zero_iff _ 223).mpr h
  push_cast at hz
  obtain ⟨hx,hy,hz⟩ := three_zero_mod _ _ _ hz
  exact ⟨(ZMod.natCast_eq_zero_iff _ 223).mp hx, (ZMod.natCast_eq_zero_iff _ 223).mp hy,
    (ZMod.natCast_eq_zero_iff _ 223).mp hz⟩

/-- A completion with rational bases has a common denominator d after clearing denominators. -/
theorem completion_divisible {f a b d x y z : ℕ}
    (he : (f^6-a^6-b^6)*d^6 = x^6+y^6+z^6) (hp : 223 ∣ f^6-a^6-b^6) :
    223 ∣ x ∧ 223 ∣ y ∧ 223 ∣ z := by
  apply three_divisible
  rw [← he]
  exact dvd_mul_of_dvd_left hp _

private theorem sum_valuation (s x y z : ℕ) (hs : 0 < s) (he : s = x^6+y^6+z^6) :
    6 ∣ padicValNat 223 s := by
  induction s using Nat.strong_induction_on generalizing x y z with
  | h s ih =>
    by_cases hp : 223 ∣ s
    · obtain ⟨⟨a,rfl⟩,⟨b,rfl⟩,⟨c,rfl⟩⟩ := three_divisible (he ▸ hp)
      let r := a^6+b^6+c^6
      have hr : s = 223^6*r := by rw [he]; dsimp [r]; ring
      have hpos : 0 < r := by
        by_contra! h
        have hz : r = 0 := by omega
        rw [hr,hz,Nat.mul_zero] at hs
        omega
      have hlt : r < s := by rw [hr]; norm_num; omega
      have hi := ih r hlt a b c hpos rfl
      rw [hr,padicValNat.mul (by decide) (by omega),padicValNat.pow,padicValNat_self,mul_one]
      exact dvd_add dvd_rfl hi
    · simp [padicValNat.eq_zero_of_not_dvd hp]

/-- Clearing any positive denominator preserves divisibility of the valuation by six. -/
theorem rational_valuation {k d x y z : ℕ} (hk : 0 < k) (hd : 0 < d)
    (he : k*d^6 = x^6+y^6+z^6) : 6 ∣ padicValNat 223 k := by
  have h := sum_valuation (k*d^6) x y z (by positivity) he
  rw [padicValNat.mul (by omega) (by positivity),padicValNat.pow] at h
  omega

/-- A single factor 223 in a rational three-term residual forces a full sixth power of 223. -/
theorem lifted_residual {k d x y z : ℕ} (hk : 0 < k) (hd : 0 < d)
    (he : k*d^6 = x^6+y^6+z^6) (hp : 223 ∣ k) : 223^6 ∣ k := by
  have hv := rational_valuation hk hd he
  have hpv := one_le_padicValNat_of_dvd (Nat.ne_of_gt hk) hp
  exact (padicValNat_dvd_iff_le (Nat.ne_of_gt hk)).mpr (by omega)

/-- If the squares of the difference and sum agree, exactly one primitive input is divisible. -/
theorem exactly_one {a b : ℕ} (hg : Nat.Coprime a b)
    (hs : ((a:ℤ)-b)^2 ≡ ((a:ℤ)+b)^2 [ZMOD 223]) :
    (223 ∣ a ∧ ¬223 ∣ b) ∨ (223 ∣ b ∧ ¬223 ∣ a) := by
  have he := (ZMod.intCast_eq_intCast_iff _ _ 223).mpr hs
  push_cast at he
  have hprod : (4 : ZMod 223)*((a:ZMod 223)*b)=0 := by linear_combination -he
  have hab := (mul_eq_zero.mp hprod).resolve_left (by decide)
  have hboth (ha : 223 ∣ a) (hb : 223 ∣ b) : False := by
    have h := Nat.dvd_gcd ha hb
    rw [hg.gcd_eq_one] at h
    exact (by decide : ¬223 ∣ 1) h
  rcases mul_eq_zero.mp hab with ha | hb
  · have ha := (ZMod.natCast_eq_zero_iff _ 223).mp ha
    exact Or.inl ⟨ha,hboth ha⟩
  · have hb := (ZMod.natCast_eq_zero_iff _ 223).mp hb
    exact Or.inr ⟨hb,fun ha => hboth ha hb⟩

private def residualFactor (a b : ℕ) :=
  b*(6*(a^4+b^4)+15*a*b*(a^2+b^2)+20*a^2*b^2)

private theorem factor_identity (a b : ℕ) :
    (a+b)^6-a^6-b^6 = a*residualFactor a b := by
  have h : (a+b)^6 = a^6+b^6 + a*residualFactor a b := by unfold residualFactor; ring
  omega

private theorem lift_input {a b d x y z : ℕ} (ha : 223 ∣ a) (hb : ¬223 ∣ b)
    (hd : 0 < d) (hk : 0 < (a+b)^6-a^6-b^6)
    (he : ((a+b)^6-a^6-b^6)*d^6 = x^6+y^6+z^6) : 223^6 ∣ a := by
  rw [factor_identity] at hk he
  have hp := lifted_residual hk hd he (dvd_mul_of_dvd_left ha _)
  have hau := (ZMod.natCast_eq_zero_iff _ 223).mpr ha
  have hbu : (b : ZMod 223) ≠ 0 := fun h => hb ((ZMod.natCast_eq_zero_iff _ 223).mp h)
  have hrf : ¬223 ∣ residualFactor a b := by
    intro h
    have hz := (ZMod.natCast_eq_zero_iff _ 223).mpr h
    unfold residualFactor at hz
    push_cast at hz
    simp [hau, hbu, (by decide : (6 : ZMod 223) ≠ 0)] at hz
  have hco := (Fact.out : Nat.Prime 223).coprime_iff_not_dvd.mpr hrf
  exact (hco.pow_left 6).dvd_of_dvd_mul_right hp

/-- In a linear five-term sextic completion, the divisible input absorbs the entire 223⁶. -/
theorem primitive_input_sixth {a b d x y z : ℕ} (hg : Nat.Coprime a b) (hd : 0 < d)
    (hk : 0 < (a+b)^6-a^6-b^6) (he : ((a+b)^6-a^6-b^6)*d^6=x^6+y^6+z^6)
    (hs : ((a:ℤ)-b)^2 ≡ ((a:ℤ)+b)^2 [ZMOD 223]) :
    (223^6 ∣ a ∧ ¬223 ∣ b) ∨ (223^6 ∣ b ∧ ¬223 ∣ a) := by
  obtain ⟨ha,hb⟩ | ⟨hb,ha⟩ := exactly_one hg hs
  · exact Or.inl ⟨lift_input ha hb hd hk he,hb⟩
  · have hswap : (b+a)^6-b^6-a^6 = (a+b)^6-a^6-b^6 := by rw [Nat.add_comm b a]; omega
    exact Or.inr ⟨lift_input hb ha hd (hswap ▸ hk) (hswap ▸ he),ha⟩

private theorem centered {n d : ℤ} (h : n%d=1 ∨ n%d=d-1) :
    ∃ k r : ℤ, n=d*k+r ∧ (r=1 ∨ r= -1) := by
  have hd := Int.emod_add_mul_ediv n d
  obtain h | h := h
  · exact ⟨n/d, 1, by omega, Or.inl rfl⟩
  · exact ⟨n/d+1, -1, by rw [mul_add,mul_one]; omega, Or.inr rfl⟩

set_option maxHeartbeats 1500000 in
/-- The two signs are independent. Their joint modulus is 2145020711094879660. -/
theorem lifted_index_bound (n : ℤ)
    (h1 : n%(324*223^5)=1 ∨ n%(324*223^5)=324*223^5-1)
    (h2 : n%24010=1 ∨ n%24010=24009) (hp : n ≠ 1) (hm : n ≠ -1) :
    739009217916569951 ≤ |n| := by
  obtain ⟨i,a,hi,ha⟩ := centered h1
  obtain ⟨j,b,hj,hb⟩ := centered (d:=24010) h2
  let t := 4136*j-30779226068995*i
  have he : n=2145020711094879660*t - 369504608958284975*a + 369504608958284976*b := by
    dsimp [t]
    linear_combination -369504608958284975*hi + 369504608958284976*hj
  clear hi hj h1 h2
  clear_value t
  have hsign : n ≤ |n| ∧ -n ≤ |n| := ⟨le_abs_self n,neg_le_abs n⟩
  rcases ha with rfl | rfl <;> rcases hb with rfl | rfl <;> omega

theorem lifted_index_sharp :
    (739009217916569951:ℤ)%(324*223^5)=324*223^5-1 ∧
    (739009217916569951:ℤ)%24010=1 := by decide

#print axioms three_zero_mod
#print axioms three_divisible
#print axioms completion_divisible
#print axioms rational_valuation
#print axioms lifted_residual
#print axioms exactly_one
#print axioms primitive_input_sixth
#print axioms lifted_index_bound
#print axioms lifted_index_sharp

end Sextic.ForcedPrime
