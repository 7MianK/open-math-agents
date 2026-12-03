import Mathlib.NumberTheory.FLT.Three
import Mathlib.Tactic

namespace Sextic.FourCubics

/-- Four cubes summing to the right-hand cube forces another integral cubic
equation for any common divisor of three of their bases. -/
theorem normalized_cube {a b c d e f g : ℕ} (hg : 0 < g)
    (h3 : f^3 = a^3+(g*b)^3+(g*c)^3+(g*d)^3)
    (h6 : f^6 = a^6+(g*b)^6+(g*c)^6+(g*d)^6+e^6) :
    ∃ z, e^2 = g*z ∧
      z^3 = 2*(a^3*(b^3+c^3+d^3) + g^3*((b*c)^3+(b*d)^3+(c*d)^3)) := by
  let s := 2*(a^3*(b^3+c^3+d^3) + g^3*((b*c)^3+(b*d)^3+(c*d)^3))
  have hp : (e^2)^3 = g^3*s := by
    dsimp [s]
    have hsq := congrArg (·^2) h3
    nlinarith only [hsq,h6]
  obtain ⟨z, hz⟩ : g ∣ e^2 := (Nat.pow_dvd_pow_iff (by decide : 3 ≠ 0)).mp ⟨s,hp⟩
  refine ⟨z,hz,Nat.eq_of_mul_eq_mul_left (pow_pos hg 3) ?_⟩
  change g^3*z^3 = g^3*s
  simpa only [hz, mul_pow] using hp

/-- The normalized sum of three cubes vanishes modulo four. -/
theorem sum_mod_four {a b c d g z P : ℕ} (ha : ¬2 ∣ a) (hg : 2 ∣ g)
    (h : z^3 = 2*(a^3*(b^3+c^3+d^3)+g^3*P)) :
    4 ∣ b^3+c^3+d^3 := by
  obtain ⟨w,hw⟩ : 2 ∣ z := Nat.prime_two.dvd_of_dvd_pow ⟨_,h⟩
  have hdiv : 4 ∣ a^3*(b^3+c^3+d^3)+g^3*P := by
    refine ⟨w^3,?_⟩
    rw [hw] at h
    nlinarith only [h]
  obtain ⟨k,hk⟩ := hg
  have hother : 4 ∣ g^3*P := ⟨2*k^3*P,by rw [hk]; ring⟩
  have hcop : (4:ℕ).Coprime (a^3) :=
    Nat.Coprime.pow 2 3 (Nat.prime_two.coprime_iff_not_dvd.mpr ha)
  exact hcop.dvd_of_dvd_mul_left ((Nat.dvd_add_left hother).mp hdiv)

private theorem cube9 (z : ZMod 9) : z^3=0 ∨ z^3=1 ∨ z^3=-1 := by
  revert z; decide +kernel

set_option maxHeartbeats 400000 in
private theorem nine_table : ∀ a b c d : ZMod 9,
    2*(a^3*(b^3+c^3+d^3)) ≠ 1 ∧ 2*(a^3*(b^3+c^3+d^3)) ≠ -1 := by
  decide +kernel

private theorem transfer {p a g z S P : ℕ} (hg : p ∣ g) (hz : p ∣ z)
    (h : z^3=2*(a^3*S+g^3*P)) : p^3 ∣ (2*a^3)*S := by
  obtain ⟨j,hj⟩ := hg
  obtain ⟨k,hk⟩ := hz
  have hother : p^3 ∣ 2*g^3*P := ⟨2*j^3*P,by rw [hj]; ring⟩
  apply (Nat.dvd_add_left hother).mp
  refine ⟨k^3,?_⟩
  rw [← mul_pow, ← hk,h]
  ring

/-- The normalized sum of three cubes vanishes modulo twenty-seven. -/
theorem sum_mod_twenty_seven {a b c d g z P : ℕ} (ha : ¬3 ∣ a) (hg : 3 ∣ g)
    (h : z^3 = 2*(a^3*(b^3+c^3+d^3) + g^3*P)) :
    27 ∣ b^3+c^3+d^3 := by
  have g9 : (g:ZMod 9)^3=0 := by
    obtain ⟨k,rfl⟩ := hg
    push_cast
    rw [mul_pow, show (3:ZMod 9)^3=0 by decide,zero_mul]
  have h9 := congrArg (fun t : ℕ => (t : ZMod 9)) h
  push_cast at h9
  simp only [g9,zero_mul,add_zero] at h9
  have hz9 : (z:ZMod 9)^3=0 := by
    rcases cube9 z with hz|hz|hz
    · exact hz
    · exact ((nine_table a b c d).1 (h9.symm.trans hz)).elim
    · exact ((nine_table a b c d).2 (h9.symm.trans hz)).elim
  have hd9 : 9 ∣ z^3 := (ZMod.natCast_eq_zero_iff _ _).mp (by push_cast; exact hz9)
  have hz := Nat.prime_three.dvd_of_dvd_pow ((show 3 ∣ 9 by decide).trans hd9)
  have hcop : (27:ℕ).Coprime (2*a^3) := Nat.Coprime.mul_right (by decide)
    (Nat.Coprime.pow 3 3 (Nat.prime_three.coprime_iff_not_dvd.mpr ha))
  exact hcop.dvd_of_dvd_mul_left (transfer hg hz h)

set_option maxHeartbeats 700000 in
private theorem seven_table : ∀ a b c d z : ZMod 7,
    z^3 = 2*(a^3*(b^3+c^3+d^3)) →
    z=0 ∨ (b^3=c^3 ∧ c^3=d^3 ∧ b≠0) := by decide +kernel

/-- At 7 the three residues either cancel to order at least three, or they
are all units with the same cubic residue. -/
theorem sum_mod_seven {a b c d g z P : ℕ} (ha : ¬7 ∣ a) (hg : 7 ∣ g)
    (h : z^3 = 2*(a^3*(b^3+c^3+d^3)+g^3*P)) :
    343 ∣ b^3+c^3+d^3 ∨
      ((b:ZMod 7)^3=(c:ZMod 7)^3 ∧ (c:ZMod 7)^3=(d:ZMod 7)^3 ∧ (b:ZMod 7)≠0) := by
  have hg7 := (ZMod.natCast_eq_zero_iff g 7).mpr hg
  have h7 := congrArg (fun n : ℕ => (n : ZMod 7)) h
  push_cast at h7
  simp only [hg7, zero_pow (by decide : 3 ≠ 0), zero_mul, add_zero] at h7
  rcases seven_table a b c d z h7 with hz | hsame
  · left
    have hp : Nat.Prime 7 := by decide
    have hcop : (343:ℕ).Coprime (2*a^3) := Nat.Coprime.mul_right (by decide)
      (Nat.Coprime.pow 3 3 (hp.coprime_iff_not_dvd.mpr ha))
    exact hcop.dvd_of_dvd_mul_left (transfer hg ((ZMod.natCast_eq_zero_iff _ _).mp hz) h)
  · exact Or.inr hsame

/-- The first base is divisible by p, and the remaining two are units whose
sum is divisible by q. The other choices of first base appear by rotation. -/
abbrev PairAt (p q u v w : ℕ) : Prop := p ∣ u ∧ ¬p ∣ v ∧ ¬p ∣ w ∧ q ∣ v+w

set_option maxHeartbeats 700000 in
private theorem pair2_table : ∀ x y z : ZMod 4,
    x^3+y^3+z^3=0 → ¬(2 ∣ x.val ∧ 2 ∣ y.val ∧ 2 ∣ z.val) →
    PairAt 2 4 x.val y.val z.val ∨ PairAt 2 4 y.val z.val x.val ∨ PairAt 2 4 z.val x.val y.val := by
  decide +kernel

set_option maxHeartbeats 1000000 in
private theorem pair3_table : ∀ x y z : ZMod 27,
    x^3+y^3+z^3=0 → ¬(3 ∣ x.val ∧ 3 ∣ y.val ∧ 3 ∣ z.val) →
    PairAt 3 9 x.val y.val z.val ∨ PairAt 3 9 y.val z.val x.val ∨ PairAt 3 9 z.val x.val y.val := by
  decide +kernel

theorem pair_at_two {b c d : ℕ} (hs : 4 ∣ b^3+c^3+d^3) (hp : ¬(2 ∣ b ∧ 2 ∣ c ∧ 2 ∣ d)) :
    PairAt 2 4 b c d ∨ PairAt 2 4 c d b ∨ PairAt 2 4 d b c := by
  have h := (ZMod.natCast_eq_zero_iff _ _).mpr hs
  push_cast at h
  have hh := pair2_table b c d h (by simp only [ZMod.val_natCast]; omega)
  simp only [ZMod.val_natCast, PairAt] at hh ⊢
  omega

theorem pair_at_three {b c d : ℕ} (hs : 27 ∣ b^3+c^3+d^3) (hp : ¬(3 ∣ b ∧ 3 ∣ c ∧ 3 ∣ d)) :
    PairAt 3 9 b c d ∨ PairAt 3 9 c d b ∨ PairAt 3 9 d b c := by
  have h := (ZMod.natCast_eq_zero_iff _ _).mpr hs
  push_cast at h
  have hh := pair3_table b c d h (by simp only [ZMod.val_natCast]; omega)
  simp only [ZMod.val_natCast, PairAt] at hh ⊢
  omega

private theorem sixth_mod_eight (m : ℕ) : m^6%8=m%2 := by
  have hm : m%2 = m%8%2 := by omega
  rw [Nat.pow_mod,hm]
  have hlt : m%8<8 := Nat.mod_lt _ (by decide)
  interval_cases m%8 <;> decide

private theorem repeated_even {a u w e f : ℕ} (ha : ¬2 ∣ a)
    (hu : 2 ∣ u) (hw : 2 ∣ w) (hpos : 0<u)
    (h3 : f^3 = a^3+u^3+u^3+w^3)
    (h6 : f^6 = a^6+u^6+u^6+w^6+e^6) : False := by
  let g := Nat.gcd u w
  let x := u/g
  let y := w/g
  have hgp : 0<g := Nat.gcd_pos_of_pos_left _ hpos
  have hg : 2 ∣ g := Nat.dvd_gcd hu hw
  have hcop : x.Coprime y := Nat.coprime_div_gcd_div_gcd hgp
  have hx : g*x=u := Nat.mul_div_cancel' (Nat.gcd_dvd_left u w)
  have hy : g*y=w := Nat.mul_div_cancel' (Nat.gcd_dvd_right u w)
  rw [← hx,← hy] at h3 h6
  obtain ⟨z,_,hz⟩ := normalized_cube hgp h3 h6
  have hpair := pair_at_two (sum_mod_four ha hg hz) (by
    rintro ⟨h1,_,h2⟩
    have := Nat.eq_one_of_dvd_coprimes hcop h1 h2
    omega)
  simp only [PairAt] at hpair
  omega

/-- The four positive cube-sum contributors must be pairwise distinct. The
displayed repeated base may occupy any pair of positions by commutativity. -/
theorem no_repeated_four {u b c e f : ℕ} (hu : 0<u)
    (h3 : f^3 = u^3+u^3+b^3+c^3) :
    f^6 ≠ u^6+u^6+b^6+c^6+e^6 := by
  induction f using Nat.strong_induction_on generalizing u b c e with
  | h f ih =>
    intro h6
    have he : 2 ∣ e := by
      apply Nat.prime_two.dvd_of_dvd_pow (n:=6)
      refine ⟨u^6+2*(u*b)^3+2*(u*c)^3+(b*c)^3,?_⟩
      have hsq := congrArg (·^2) h3
      nlinarith only [hsq,h6]
    have hmod := congrArg (·%8) h6
    simp only [Nat.add_mod (u^6+u^6+b^6+c^6) (e^6),
      Nat.add_mod (u^6+u^6+b^6) (c^6),Nat.add_mod (u^6+u^6) (b^6),
      Nat.add_mod (u^6) (u^6), sixth_mod_eight] at hmod
    have hu2 : 2 ∣ u := by omega
    by_cases hb : 2 ∣ b
    · by_cases hc : 2 ∣ c
      · obtain ⟨U,rfl⟩ := hu2
        obtain ⟨B,rfl⟩ := hb
        obtain ⟨C,rfl⟩ := hc
        obtain ⟨E,rfl⟩ := he
        have hf : 2 ∣ f := by omega
        obtain ⟨F,rfl⟩ := hf
        have h3' : F^3=U^3+U^3+B^3+C^3 := by nlinarith only [h3]
        have h6' : F^6=U^6+U^6+B^6+C^6+E^6 := by nlinarith only [h6]
        have hU : 0<U := by omega
        have hF : 0<F^3 := by rw [h3']; positivity
        have hp : 0<F := Nat.pos_of_ne_zero (by rintro rfl; simp at hF)
        exact ih F (by omega) hU h3' h6'
      · apply repeated_even hc hu2 hb hu
        · simpa only [add_assoc,add_comm,add_left_comm] using h3
        · simpa only [add_assoc,add_comm,add_left_comm] using h6
    · have hc : 2 ∣ c := by omega
      apply repeated_even hb hu2 hc hu
      · simpa only [add_assoc,add_comm,add_left_comm] using h3
      · simpa only [add_assoc,add_comm,add_left_comm] using h6

/-- The omitted fifth base lies above the smaller of any two positive
selected bases. In particular it exceeds the second largest selected base. -/
theorem omitted_above_smaller {a b c d e f : ℕ} (ha : 0<a) (hab : a≤b)
    (h3 : f^3=a^3+b^3+c^3+d^3) (h6 : f^6=a^6+b^6+c^6+d^6+e^6) : a<e := by
  have eq : e^6=2*((a*b)^3+(a*c)^3+(a*d)^3+(b*c)^3+(b*d)^3+(c*d)^3) := by
    have hsq := congrArg (·^2) h3
    nlinarith only [hsq,h6]
  have hmul : a^2≤a*b := by simpa [pow_two] using Nat.mul_le_mul_left a hab
  have bound := Nat.pow_le_pow_left hmul 3
  rw [← pow_mul] at bound
  change a^6 ≤ (a*b)^3 at bound
  have hpos := pow_pos ha 6
  by_contra! h
  have := Nat.pow_le_pow_left h 6
  omega

theorem no_two_cubes {a b f : ℕ} (ha : 0<a) (hb : 0<b) (hf : 0<f) :
    f^3 ≠ a^3+b^3 := (fermatLastTheoremThree a b f ha.ne' hb.ne' hf.ne').symm

end Sextic.FourCubics

#print axioms Sextic.FourCubics.normalized_cube
#print axioms Sextic.FourCubics.sum_mod_four
#print axioms Sextic.FourCubics.sum_mod_twenty_seven
#print axioms Sextic.FourCubics.no_two_cubes

#print axioms Sextic.FourCubics.pair_at_two
#print axioms Sextic.FourCubics.pair_at_three
#print axioms Sextic.FourCubics.sum_mod_seven

#print axioms Sextic.FourCubics.no_repeated_four

#print axioms Sextic.FourCubics.omitted_above_smaller
