import Mathlib.NumberTheory.FLT.Three
import Mathlib.Tactic

namespace Sextic

private theorem sixth_mod_eight (u : ℕ) : u ^ 6 % 8 = u % 2 := by
  rw [Nat.pow_mod]
  have h : u % 2 = (u % 8) % 2 := by omega
  rw [h]
  have : u % 8 < 8 := Nat.mod_lt _ (by decide)
  interval_cases u % 8 <;> decide

private theorem cube_odd {u : ℕ} (hu : u % 2 = 1) : u ^ 3 % 2 = 1 := by
  rw [Nat.pow_mod, hu]

private theorem four_equal_primitive {x y f : ℕ} (hy : 0 < y) (hxy : x.Coprime y)
    (heq : x^6 + 4*y^6 = f^6) : False := by
  have hmod := congrArg (· % 8) heq
  simp only [Nat.add_mod (x^6), Nat.mul_mod 4 (y^6), sixth_mod_eight] at hmod
  have hxodd : x % 2 = 1 := by
    by_contra hx
    have hyodd : y % 2 = 1 := by
      by_contra hn
      have htwo := Nat.eq_one_of_dvd_coprimes hxy (k := 2) (by omega) (by omega)
      omega
    rw [hyodd] at hmod
    omega
  have hfodd : f % 2 = 1 := by omega
  have hcop : x.Coprime f := by
    by_contra hc
    obtain ⟨p,hp,hpx,hpf⟩ := Nat.Prime.not_coprime_iff_dvd.mp hc
    have hd : p ∣ 4 * y^6 := (Nat.dvd_add_right (dvd_pow hpx (by decide : 6 ≠ 0))).mp
      (heq ▸ dvd_pow hpf (by decide : 6 ≠ 0))
    rcases hp.dvd_mul.mp hd with hp4 | hpy
    · have hp2 : p ∣ 2 := hp.dvd_of_dvd_pow (n := 2) hp4
      have : p = 2 := (Nat.dvd_prime Nat.prime_two).mp hp2 |>.resolve_left hp.ne_one
      subst p
      omega
    · exact hp.ne_one (Nat.eq_one_of_dvd_coprimes hxy hpx (hp.dvd_of_dvd_pow hpy))
  have hxlt : x^3 < f^3 := by
    have hy6 : 0 < y^6 := pow_pos hy _
    by_contra! hn
    have hh := Nat.pow_le_pow_left hn 2
    simp only [← pow_mul] at hh
    change f ^ 6 ≤ x ^ 6 at hh
    omega
  let A := (f^3 + x^3) / 2
  let B := (f^3 - x^3) / 2
  have hfo := cube_odd hfodd
  have hxo := cube_odd hxodd
  have hab : A+B = f^3 := by dsimp [A,B]; omega
  have hdiff : A-B = x^3 := by dsimp [A,B]; omega
  have hsub : A = B + x^3 := by dsimp [A,B]; omega
  have hprod : A*B = y^6 := by
    rw [← show (f^3)^2 = f^6 by ring, ← hab] at heq
    rw [← show (x^3)^2 = x^6 by ring] at heq
    rw [hsub] at heq ⊢
    nlinarith
  have hcAB : A.Coprime B := by
    apply Nat.coprime_iff_gcd_eq_one.mpr
    have ha := Nat.gcd_dvd_left A B
    have hb := Nat.gcd_dvd_right A B
    apply Nat.eq_one_of_dvd_coprimes (hcop.pow 3 3)
    · exact hdiff ▸ Nat.dvd_sub ha hb
    · exact hab ▸ dvd_add ha hb
  have hua : IsUnit (gcd A B) := Nat.isUnit_iff.mpr hcAB
  have hub : IsUnit (gcd B A) := Nat.isUnit_iff.mpr hcAB.symm
  obtain ⟨u,hu⟩ := exists_eq_pow_of_mul_eq_pow hua hprod
  obtain ⟨v,hv⟩ := exists_eq_pow_of_mul_eq_pow hub ((Nat.mul_comm A B) ▸ hprod)
  have hu0 : u ≠ 0 := by rintro rfl; simp [hu] at hprod; omega
  have hv0 : v ≠ 0 := by rintro rfl; simp [hv] at hprod; omega
  apply fermatLastTheoremThree (u^2) (v^2) f (pow_ne_zero _ hu0) (pow_ne_zero _ hv0) (by omega)
  simpa only [← pow_mul, ← hu, ← hv] using hab

/-- Four equal summands cannot occur in a five-to-one equality of positive sixth powers. -/
theorem four_equal_impossible {x y f : ℕ} (hy : 0 < y) : x^6 + 4*y^6 ≠ f^6 := by
  intro h
  let g := x.gcd y
  have hg : 0 < g := Nat.gcd_pos_of_pos_right _ hy
  have hx : g ∣ x := Nat.gcd_dvd_left _ _
  have hgy : g ∣ y := Nat.gcd_dvd_right _ _
  have hf : g ∣ f := by
    apply (Nat.pow_dvd_pow_iff (by decide : 6 ≠ 0)).mp
    rw [← h]
    exact dvd_add (pow_dvd_pow_of_dvd hx _) (dvd_mul_of_dvd_right (pow_dvd_pow_of_dvd hgy _) _)
  apply four_equal_primitive (x := x/g) (y := y/g) (f := f/g)
    (Nat.div_gcd_pos_of_pos_right _ hy) (Nat.coprime_div_gcd_div_gcd hg)
  apply mul_right_cancel₀ (b := g^6) (pow_ne_zero _ hg.ne')
  calc
    ((x/g)^6 + 4*(y/g)^6)*g^6 = (x/g*g)^6 + 4*(y/g*g)^6 := by ring
    _ = (f/g*g)^6 := by rw [Nat.div_mul_cancel hx, Nat.div_mul_cancel hgy, Nat.div_mul_cancel hf, h]
    _ = (f/g)^6*g^6 := by ring

end Sextic
#print axioms Sextic.four_equal_impossible

namespace Sextic

private theorem three_two_primitive {x y f : ℕ} (hxy : x.Coprime y)
    (heq : 3*x^6 + 2*y^6 = f^6) : False := by
  have hmod := congrArg (· % 8) heq
  simp only [Nat.add_mod (3*x^6), Nat.mul_mod 3 (x^6), Nat.mul_mod 2 (y^6),
    sixth_mod_eight] at hmod
  have hx : 2 ∣ x := by omega
  have hy : 2 ∣ y := by omega
  exact (by decide : 2 ≠ 1) (Nat.eq_one_of_dvd_coprimes hxy hx hy)

/-- Three copies of one base and two copies of another cannot sum to a sixth power. -/
theorem three_two_impossible {x y f : ℕ} (hy : 0 < y) : 3*x^6 + 2*y^6 ≠ f^6 := by
  intro h
  let g := x.gcd y
  have hg : 0 < g := Nat.gcd_pos_of_pos_right _ hy
  have hx : g ∣ x := Nat.gcd_dvd_left _ _
  have hgy : g ∣ y := Nat.gcd_dvd_right _ _
  have hf : g ∣ f := by
    apply (Nat.pow_dvd_pow_iff (by decide : 6 ≠ 0)).mp
    rw [← h]
    exact dvd_add (dvd_mul_of_dvd_right (pow_dvd_pow_of_dvd hx _) _)
      (dvd_mul_of_dvd_right (pow_dvd_pow_of_dvd hgy _) _)
  apply three_two_primitive (x := x/g) (y := y/g) (f := f/g) (Nat.coprime_div_gcd_div_gcd hg)
  apply mul_right_cancel₀ (b := g^6) (pow_ne_zero _ hg.ne')
  calc
    (3*(x/g)^6 + 2*(y/g)^6)*g^6 = 3*(x/g*g)^6 + 2*(y/g*g)^6 := by ring
    _ = (f/g*g)^6 := by rw [Nat.div_mul_cancel hx, Nat.div_mul_cancel hgy, Nat.div_mul_cancel hf, h]
    _ = (f/g)^6*g^6 := by ring

/-- Any five-to-one solution in positive integers would require at least three distinct
    bases on its five-term side. The two proposed values need not be distinct. -/
theorem two_values_impossible {u v a b c d e f : ℕ} (hu : 0 < u) (hv : 0 < v)
    (ha : a = u ∨ a = v) (hb : b = u ∨ b = v) (hc : c = u ∨ c = v)
    (hd : d = u ∨ d = v) (he : e = u ∨ e = v) :
    a^6 + b^6 + c^6 + d^6 + e^6 ≠ f^6 := by
  have h0 := four_equal_impossible (x := u) (y := u) (f := f) hu
  have h1 := four_equal_impossible (x := v) (y := u) (f := f) hu
  have h2 := three_two_impossible (x := u) (y := v) (f := f) hv
  have h3 := three_two_impossible (x := v) (y := u) (f := f) hu
  have h4 := four_equal_impossible (x := u) (y := v) (f := f) hv
  have h5 := four_equal_impossible (x := v) (y := v) (f := f) hv
  rcases ha with rfl | rfl <;> rcases hb with h | h <;> subst b <;>
    rcases hc with h | h <;> subst c <;> rcases hd with h | h <;> subst d <;>
    rcases he with h | h <;> subst e <;> omega

end Sextic
#print axioms Sextic.two_values_impossible
