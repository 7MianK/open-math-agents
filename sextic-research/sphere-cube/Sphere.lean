import Mathlib

namespace Sextic.SphereCube

def model (X : ℚ) : ℚ := X^3 - 27*X^2 + 432*X - 1728

/-- The elementary birational change from the cubic in the sum and product. -/
theorem to_model {s t : ℚ} (h : s^3 + t^3 - 3*s*t = 1) :
    1+s+t ≠ 0 ∧
    (72*(s-t)/(1+s+t))^2 = model (24/(1+s+t)) := by
  have hd : 1+s+t ≠ 0 := by
    intro he
    have ht : t = -1-s := by linarith
    rw [ht] at h
    ring_nf at h
    contradiction
  refine ⟨hd, ?_⟩
  unfold model
  field_simp
  linear_combination 6912*h

theorem inverse_coordinates {s t : ℚ} (hd : 1+s+t ≠ 0) :
    let X := 24/(1+s+t)
    let Y := 72*(s-t)/(1+s+t)
    (72 - 3*X + Y)/(6*X) = s ∧ (72 - 3*X - Y)/(6*X) = t := by
  dsimp
  constructor <;> field_simp <;> ring

theorem from_model {X Y : ℚ} (h : Y^2 = model X) :
    let s := (72 - 3*X + Y)/(6*X)
    let t := (72 - 3*X - Y)/(6*X)
    s^3 + t^3 - 3*s*t = 1 := by
  have hX : X ≠ 0 := by
    intro hz
    rw [hz] at h
    norm_num [model] at h
    nlinarith [sq_nonneg Y]
  dsimp
  unfold model at h
  field_simp
  linear_combination 432*h

/-- The only external input is the finite-point classification proved in the
rank and torsion certificate. -/
def FinitePointClassification : Prop :=
  ∀ X Y : ℚ, Y^2 = model X → X=12 ∧ (Y=36 ∨ Y= -36)

theorem symmetric_cube_equation (hc : FinitePointClassification) {x y : ℚ}
    (h : x^3 + y^3 + x^3*y^3 = 1) :
    (x=0 ∧ y=1) ∨ (x=1 ∧ y=0) := by
  let s := x+y
  let t := x*y
  have hst : s^3+t^3-3*s*t=1 := by dsimp [s,t]; linear_combination h
  obtain ⟨hd, hpoint⟩ := to_model hst
  obtain ⟨hX,hY⟩ := hc _ _ hpoint
  obtain ⟨hs,ht⟩ := inverse_coordinates hd
  rw [hX] at hs ht
  rcases hY with hY | hY <;> rw [hY] at hs ht <;> norm_num at hs ht
  · have hxy : x*y = 0 := ht.symm
    rcases mul_eq_zero.mp hxy with hx | hy
    · exact Or.inl ⟨hx, by dsimp [s] at hs; linarith⟩
    · exact Or.inr ⟨by dsimp [s] at hs; linarith, hy⟩
  · dsimp [s,t] at hs ht
    nlinarith [sq_nonneg (x-y)]

theorem no_cube_ratio (hc : FinitePointClassification) {F E : ℚ}
    (hF : 0 < F) (hE : 0 < E) (hEF : E < F) (y : ℚ) :
    (F^3-E^3)/(F^3+E^3) ≠ y^3 := by
  intro h
  have heq : (E/F)^3+y^3+(E/F)^3*y^3 = 1 := by
    have hb := (div_eq_iff (by positivity : F^3+E^3 ≠ 0)).mp h
    field_simp
    linear_combination -hb
  rcases symmetric_cube_equation hc heq with hxy | hxy
  · exact (ne_of_gt (div_pos hE hF)) hxy.1
  · exact (ne_of_lt ((div_lt_one hF).mpr hEF)) hxy.1

/-- Coordinates here are the five signed cubes on the unit four-sphere. -/
theorem slope_identity {a b c d E F : ℚ}
    (h : a^6+b^6+c^6+d^6+E^6=F^6) (hd : F^3+E^3 ≠ 0) :
    (a^3/(F^3+E^3))^2 + (b^3/(F^3+E^3))^2 +
    (c^3/(F^3+E^3))^2 + (d^3/(F^3+E^3))^2 = (F^3-E^3)/(F^3+E^3) := by
  field_simp
  linear_combination h

theorem cube_norm_family (hc : FinitePointClassification) {K : ℚ}
    (hK : 0 < K) (hn : K ≠ 1) (y : ℚ) :
    (1-K^3)/(1+K^3) ≠ y^3 := by
  intro he
  have h := (div_eq_iff (by positivity : 1+K^3 ≠ 0)).mp he
  have hs : K^3+y^3+K^3*y^3=1 := by linear_combination -h
  rcases symmetric_cube_equation hc hs with hxy | hxy
  · exact (ne_of_gt hK) hxy.1
  · exact hn hxy.1

theorem parameter_norm (a b c d : ℚ) :
    let K := a^6+b^6+c^6+d^6
    (K*a^3)^2+(K*b^3)^2+(K*c^3)^2+(K*d^3)^2=K^3 := by
  dsimp
  ring

end Sextic.SphereCube

#print axioms Sextic.SphereCube.to_model
#print axioms Sextic.SphereCube.inverse_coordinates
#print axioms Sextic.SphereCube.from_model
#print axioms Sextic.SphereCube.symmetric_cube_equation
#print axioms Sextic.SphereCube.no_cube_ratio
#print axioms Sextic.SphereCube.slope_identity
#print axioms Sextic.SphereCube.cube_norm_family
#print axioms Sextic.SphereCube.parameter_norm
