import Mathlib.NumberTheory.FLT.Three
import Mathlib.Tactic

namespace Sextic.FourLinear

private theorem coprime_aux {u v : ℕ} (hc : u.Coprime v) (hu : Odd u) (hv : Even v) :
    (u^2+v^2).Coprime (6*u^16) := by
  have hpu : (u^2+v^2).Coprime u := by
    by_contra h
    obtain ⟨p,hp,hpl,hpu⟩ := Nat.Prime.not_coprime_iff_dvd.mp h
    have hpv := hp.dvd_of_dvd_pow ((Nat.dvd_add_right (dvd_pow hpu (by decide : 2≠0))).mp hpl)
    exact hp.ne_one (Nat.eq_one_of_dvd_coprimes hc hpu hpv)
  have h2 : (2:ℕ).Coprime (u^2+v^2) := by
    apply Nat.prime_two.coprime_iff_not_dvd.mpr
    obtain ⟨a,ha⟩ := hu
    obtain ⟨b,hb⟩ := hv
    rw [ha,hb]
    intro hd
    have h := (ZMod.natCast_eq_zero_iff _ 2).mpr hd
    push_cast at h
    ring_nf at h
    simp [show (4:ZMod 2)=0 by decide] at h
  have h3 : (3:ℕ).Coprime (u^2+v^2) := by
    apply Nat.prime_three.coprime_iff_not_dvd.mpr
    intro hd
    have h := (ZMod.natCast_eq_zero_iff _ 3).mpr hd
    push_cast at h
    have table : ∀ x y : ZMod 3, x^2+y^2=0 → x=0 ∧ y=0 := by decide +kernel
    obtain ⟨h1,h2⟩ := table u v h
    exact Nat.prime_three.ne_one (Nat.eq_one_of_dvd_coprimes hc
      ((ZMod.natCast_eq_zero_iff _ _).mp h1) ((ZMod.natCast_eq_zero_iff _ _).mp h2))
  exact (h2.symm.mul_right h3.symm).mul_right (hpu.pow_right 16)

/-- A four-term geometric progression in the four-linear slice would require
the sum of the squares of the reduced ratio parameters to be a sixth power. -/
theorem square_sum_is_sixth {u v e : ℕ} (hc : u.Coprime v) (hu : Odd u) (hv : Even v)
    (h6 : ((u+v)*(u^2+v^2))^6=e^6+(u^6+v^6)*(u^12+v^12)) :
    ∃ w, u^2+v^2=w^6 := by
  let L:=u^2+v^2
  have hL : 0<L := by obtain ⟨k,hk⟩ := hu; dsimp [L]; rw [hk]; positivity
  have hrel : L*((u+v)^6*L^5+u^2*v^2*(u^12+v^12)) =
      e^6+ L*((u^4+v^4)*(u^12+v^12)) := by
    dsimp [L]
    zify at h6 ⊢
    linear_combination h6
  have hg : L ∣ e^6 := (Nat.dvd_add_left (dvd_mul_right L _)).mp
    (hrel ▸ dvd_mul_right L _)
  obtain ⟨q,hq⟩ := hg
  rw [hq, ← Nat.mul_add] at hrel
  have hh := Nat.eq_of_mul_eq_mul_left hL hrel
  have zeroL : (L:ZMod L)=0 := ZMod.natCast_self L
  have hs : (u:ZMod L)^2+(v:ZMod L)^2=0 := by
    have hh : ((u^2+v^2 : ℕ):ZMod L)=0 := zeroL
    push_cast at hh
    exact hh
  have hv2 : (v:ZMod L)^2= -(u:ZMod L)^2 := by linear_combination hs
  have hcmod := congrArg (fun n : ℕ => (n:ZMod L)) hh
  push_cast at hcmod
  rw [zeroL, show (v:ZMod L)^12=((v:ZMod L)^2)^6 by ring,
    show (v:ZMod L)^4=((v:ZMod L)^2)^2 by ring, hv2] at hcmod
  have hsum : L ∣ q+6*u^16 := (ZMod.natCast_eq_zero_iff _ _).mp (by
    push_cast
    linear_combination -hcmod)
  have hcop : L.Coprime q := by
    by_contra h
    obtain ⟨p,hp,hpl,hpq⟩ := Nat.Prime.not_coprime_iff_dvd.mp h
    have hdiv := (Nat.dvd_add_right hpq).mp (hpl.trans hsum)
    exact hp.ne_one (Nat.eq_one_of_dvd_coprimes (coprime_aux hc hu hv) hpl hdiv)
  exact exists_eq_pow_of_mul_eq_pow (Nat.isUnit_iff.mpr hcop) hq.symm

private theorem finite13 : ∀ x y z : ZMod 13,
    z^6 = (243*x^6)^2+(2*y^6)^2 → x=0 ∧ y=0 := by decide +kernel

private theorem finite7 : ∀ x y z : ZMod 7,
    z^6 = (243*x^6)^2+(32*y^6)^2 → x=0 ∧ y=0 := by decide +kernel

theorem exclude_243_two {x y z : ℕ} (hc : x.Coprime y) :
    z^6 ≠ (243*x^6)^2+(2*y^6)^2 := by
  intro h
  have hh := congrArg (fun t : ℕ => (t:ZMod 13)) h
  push_cast at hh
  obtain ⟨hx,hy⟩ := finite13 x y z hh
  have h1 := Nat.eq_one_of_dvd_coprimes hc ((ZMod.natCast_eq_zero_iff _ _).mp hx)
    ((ZMod.natCast_eq_zero_iff _ _).mp hy)
  omega

theorem exclude_243_thirty_two {x y z : ℕ} (hc : x.Coprime y) :
    z^6 ≠ (243*x^6)^2+(32*y^6)^2 := by
  intro h
  have hh := congrArg (fun t : ℕ => (t:ZMod 7)) h
  push_cast at hh
  obtain ⟨hx,hy⟩ := finite7 x y z hh
  have h1 := Nat.eq_one_of_dvd_coprimes hc ((ZMod.natCast_eq_zero_iff _ _).mp hx)
    ((ZMod.natCast_eq_zero_iff _ _).mp hy)
  omega

/-- The other terminal allocations force a nonzero-ordinate point on the
short Mordell curve considered in the elementary 2-isogeny certificate. -/
theorem to_mordell {x v w : ℕ} (hx : 0<x) (hv : 0<v)
    (h : w^6=(x^6)^2+v^2) : ∃ X Y : ℚ, 0<Y ∧ Y^2=X^3-1 := by
  refine ⟨((w:ℚ)/x^2)^2, (v:ℚ)/x^6, by positivity, ?_⟩
  have hxq : (x:ℚ)≠0 := by positivity
  have hq : (w:ℚ)^6=((x:ℚ)^6)^2+(v:ℚ)^2 := by exact_mod_cast h
  field_simp
  nlinarith only [hq]

end Sextic.FourLinear

#print axioms Sextic.FourLinear.square_sum_is_sixth

#print axioms Sextic.FourLinear.exclude_243_two
#print axioms Sextic.FourLinear.exclude_243_thirty_two
#print axioms Sextic.FourLinear.to_mordell
