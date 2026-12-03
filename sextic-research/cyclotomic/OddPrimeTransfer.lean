import Mathlib

/-!
# Odd prime exponents in a difference of sixth powers

The statements below concern an omitted summand e and the right-hand base f.
Their ratio is reduced to u/v before taking its residue in a finite field.
-/

namespace Sextic.Cyclotomic

def quartic (u v : ℕ) := u^4 + u^2*v^2 + v^4

theorem prime_behavior {u v p : ℕ} [Fact p.Prime] (hp3 : p ≠ 3) (huv : v < u)
    (hcop : u.Coprime v) (hdiv : p ∣ quartic u v) :
    let r := (u : ZMod p) / (v : ZMod p)
    (v : ZMod p) ≠ 0 ∧ (u : ZMod p) ≠ 0 ∧ orderOf (r^2) = 3 ∧
    (orderOf r = 3 ∨ orderOf r = 6) ∧ p % 3 = 1 ∧ ¬ p ∣ (u^2-v^2) := by
  have hp : p.Prime := Fact.out
  let r := (u : ZMod p) / (v : ZMod p)
  have hH0 := (ZMod.natCast_eq_zero_iff _ p).mpr hdiv
  simp only [quartic, Nat.cast_add, Nat.cast_mul, Nat.cast_pow] at hH0
  have hnot (hu : (u : ZMod p) = 0) (hv : (v : ZMod p) = 0) : False :=
    Nat.Prime.not_coprime_iff_dvd.mpr ⟨p, hp, (ZMod.natCast_eq_zero_iff _ p).mp hu,
      (ZMod.natCast_eq_zero_iff _ p).mp hv⟩ hcop
  have hv : (v : ZMod p) ≠ 0 := by
    intro h
    exact hnot (by simpa [h] using hH0) h
  have hu : (u : ZMod p) ≠ 0 := by
    intro h
    exact hnot h (by simpa [h] using hH0)
  have h3 : (3 : ZMod p) ≠ 0 := by
    intro h
    have hd := (ZMod.natCast_eq_zero_iff 3 p).mp h
    exact hp3 ((Nat.prime_dvd_prime_iff_eq hp Nat.prime_three).mp hd)
  have hquart : r^4 + r^2 + 1 = 0 := by
    dsimp [r]
    field_simp
    linear_combination hH0
  have hr2 : r^2 ≠ 1 := by
    intro h
    have hh : r^4 = 1 := by rw [show 4 = 2 * 2 by decide, pow_mul, h, one_pow]
    rw [hh, h] at hquart
    exact h3 (by convert hquart using 1; norm_num)
  have hr6 : r^6 = 1 := by linear_combination (r^2-1)*hquart
  have ho : orderOf (r^2) = 3 := orderOf_eq_prime (by rw [← pow_mul]; exact hr6) hr2
  have ho3 : 3 ∣ orderOf r := ho ▸ orderOf_pow_dvd (x := r) 2
  have hbound : orderOf r ≤ 6 := Nat.le_of_dvd (by decide) (orderOf_dvd_of_pow_eq_one hr6)
  have hnzero : orderOf r ≠ 0 := fun h => by simpa [h] using (orderOf_dvd_of_pow_eq_one hr6)
  have hres : 3 ∣ p-1 := ho ▸ ZMod.orderOf_dvd_card_sub_one (pow_ne_zero 2 (div_ne_zero hu hv))
  refine ⟨hv, hu, ho, (show orderOf r = 3 ∨ orderOf r = 6 from by omega), by have := hp.pos; omega, ?_⟩
  intro hd
  have h := (ZMod.natCast_eq_zero_iff _ p).mpr hd
  rw [Nat.cast_sub (Nat.pow_le_pow_left huv.le 2), Nat.cast_pow, Nat.cast_pow, sub_eq_zero] at h
  apply hr2
  dsimp [r]
  rw [div_pow, h, div_self (pow_ne_zero _ hv)]

theorem odd_prime_of_squareclass {N : ℕ} (hN : 0 < N)
    (h1 : ∀ k : ℕ, N ≠ k^2) (h3 : ∀ k : ℕ, N ≠ 3*k^2) :
    ∃ p : ℕ, p.Prime ∧ p ≠ 3 ∧ p ∣ N ∧ Odd (N.factorization p) := by
  obtain ⟨a, b, ha, hb, hba, hfree⟩ := Nat.sq_mul_squarefree_of_pos hN
  have hnd : ¬a ∣ 3 := by
    intro had
    rcases (Nat.dvd_prime Nat.prime_three).mp had with he | he
    · exact h1 b (by simpa [he] using hba.symm)
    · exact h3 b (by simpa [he, mul_comm] using hba.symm)
  have hnsub : ¬ a.primeFactors ⊆ (3:ℕ).primeFactors := by
    intro h
    have hd := (Nat.prod_primeFactors_dvd_iff (n := a) (k := 3) (by decide)).mpr h
    exact hnd (by simpa [Nat.prod_primeFactors_of_squarefree hfree] using hd)
  obtain ⟨p, hp, hnp⟩ := Finset.not_subset.mp hnsub
  have hprime := Nat.prime_of_mem_primeFactors hp
  have hda := Nat.dvd_of_mem_primeFactors hp
  refine ⟨p, hprime, ?_, ?_, ?_⟩
  · rintro rfl; exact hnp (Nat.prime_three.mem_primeFactors (dvd_refl _) (by decide))
  · rw [← hba]; exact dvd_mul_of_dvd_right hda _
  · rw [← hba, Nat.factorization_mul (pow_ne_zero _ hb.ne') ha.ne',
      Finsupp.add_apply, Nat.factorization_pow, Finsupp.smul_apply, smul_eq_mul,
      Nat.factorization_eq_one_of_squarefree hfree hprime hda]
    exact ⟨b.factorization p, rfl⟩

theorem factor_difference {g u v : ℕ} (hvu : v ≤ u) :
    (g*u)^6 - (g*v)^6 = g^6 * (u^2-v^2) * quartic u v := by
  have h6 : (g*v)^6 ≤ (g*u)^6 := Nat.pow_le_pow_left (Nat.mul_le_mul_left g hvu) 6
  have h2 : v^2 ≤ u^2 := Nat.pow_le_pow_left hvu 2
  zify [h6, h2, quartic]
  ring

theorem valuation_transfer {g u v p : ℕ} (hg : g ≠ 0) (hvu : v < u)
    (hcop : u.Coprime v) (hp : p.Prime) (hp3 : p ≠ 3)
    (hd : p ∣ quartic u v) :
    ((g*u)^6 - (g*v)^6).factorization p =
      6 * g.factorization p + (quartic u v).factorization p := by
  let : Fact p.Prime := ⟨hp⟩
  obtain ⟨_, _, _, _, _, hnot⟩ := prime_behavior hp3 hvu hcop hd
  have hdiff : u^2-v^2 ≠ 0 := Nat.sub_ne_zero_of_lt (Nat.pow_lt_pow_left hvu (by decide))
  have hH : quartic u v ≠ 0 := by
    have : 0 < u := by omega
    unfold quartic
    positivity
  rw [factor_difference hvu.le, Nat.factorization_mul (mul_ne_zero (pow_ne_zero _ hg) hdiff) hH,
    Finsupp.add_apply, Nat.factorization_mul (pow_ne_zero _ hg) hdiff, Finsupp.add_apply,
    Nat.factorization_pow, Finsupp.smul_apply, smul_eq_mul, Nat.factorization_eq_zero_of_not_dvd hnot,
    add_zero]

theorem transfer {g u v p : ℕ} (hg : g ≠ 0) (hvu : v < u)
    (hcop : u.Coprime v) (hp : p.Prime) (hp3 : p ≠ 3)
    (hd : p ∣ quartic u v) (ho : Odd ((quartic u v).factorization p)) :
    p % 3 = 1 ∧ Odd (((g*u)^6 - (g*v)^6).factorization p) := by
  let : Fact p.Prime := ⟨hp⟩
  obtain ⟨_, _, _, _, hres, _⟩ := prime_behavior hp3 hvu hcop hd
  refine ⟨hres, ?_⟩
  rw [valuation_transfer hg hvu hcop hp hp3 hd]
  obtain ⟨k, hk⟩ := ho
  exact ⟨3*g.factorization p + k, by omega⟩

/-- The two squareclass exclusions are the separate elliptic-curve descent inputs.
    Everything following them, including the reduction of a noncoprime ratio, is
    formalized here. -/
theorem difference_criterion
    (square_exclusion : ∀ u v : ℕ, 0 < v → v < u → ∀ k : ℕ, quartic u v ≠ k^2)
    (triple_exclusion : ∀ u v : ℕ, 0 < v → v < u → ∀ k : ℕ, quartic u v ≠ 3*k^2)
    {f e : ℕ} (he : 0 < e) (hfe : e < f) :
    ∃ p : ℕ, p.Prime ∧ p % 3 = 1 ∧ Odd ((f^6-e^6).factorization p) := by
  obtain ⟨g, u, v, hg, hc, hf, hev⟩ :=
    Nat.exists_coprime' (Nat.gcd_pos_of_pos_right f he)
  have hv : 0 < v := by
    by_contra! h
    have hv0 : v = 0 := by omega
    simp [hv0] at hev
    omega
  have hvu : v < u := by
    exact Nat.lt_of_mul_lt_mul_right (show v*g < u*g from by simpa only [← hev, ← hf] using hfe)
  have hpos : 0 < quartic u v := by unfold quartic; positivity
  obtain ⟨p, hp, hp3, hd, ho⟩ := odd_prime_of_squareclass hpos
    (square_exclusion u v hv hvu) (triple_exclusion u v hv hvu)
  have hresult := transfer hg.ne' hvu hc hp hp3 hd ho
  refine ⟨p, hp, hresult.1, ?_⟩
  simpa only [hf, hev, Nat.mul_comm g u, Nat.mul_comm g v] using hresult.2

theorem omitted_term_criterion
    (square_exclusion : ∀ u v : ℕ, 0 < v → v < u → ∀ k : ℕ, quartic u v ≠ k^2)
    (triple_exclusion : ∀ u v : ℕ, 0 < v → v < u → ∀ k : ℕ, quartic u v ≠ 3*k^2)
    {K e f : ℕ} (hK : K + e^6 = f^6) (he : 0 < e) (hfe : e < f) :
    ∃ p : ℕ, p.Prime ∧ p % 3 = 1 ∧ Odd (K.factorization p) := by
  have h := difference_criterion square_exclusion triple_exclusion he hfe
  rwa [← hK, Nat.add_sub_cancel] at h

end Sextic.Cyclotomic
