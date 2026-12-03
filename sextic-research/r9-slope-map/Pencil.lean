import Mathlib

namespace SexticPencil

/-- The two cubes defining the slope yield the first hyperelliptic quotient. -/
theorem firstQuotient (x y w n : ℚ) (h : x^6 + y^6 + 1 = n*w^6) :
    (x^3-y^3)^2 = 2*n*w^6 - ((x^3+y^3)^2+2) := by
  linear_combination 2*h

/-- The same point supplies a second hyperelliptic quotient, with either cube as denominator. -/
theorem mixedQuotient (x y w n : ℚ) (hx : x ≠ 0)
    (h : x^6 + y^6 + 1 = n*w^6) :
    ((1+(x^3+y^3)^2)/x^3-(x^3+y^3))^2 =
      n*(1+(x^3+y^3)^2)*(w/x)^6-((x^3+y^3)^2+2) := by
  field_simp
  linear_combination (1+(x^3+y^3)^2)*h

/-- Positive homogeneous integer coordinates on the first surface recover a witness. -/
theorem recoverFirst (u v z w : ℕ) (hu : 0<u) (hv : 0<v) (hz : 0<z) (hw : 0<w)
    (h : u^6+v^6+z^6 = 131944506981915861938433*w^6) :
    ∃ a b c d e f : ℕ, 0<a ∧ 0<b ∧ 0<c ∧ 0<d ∧ 0<e ∧ 0<f ∧
      a^6+b^6+c^6+d^6+e^6=f^6 := by
  refine ⟨235298*w,75087*w,42*u,42*v,42*z,310385*w,by positivity,
    by positivity,by positivity,by positivity,by positivity,by positivity,?_⟩
  calc
    _ = (235298^6+75087^6)*w^6+42^6*(u^6+v^6+z^6) := by ring
    _ = (310385*w)^6 := by rw [h]; ring

#print axioms firstQuotient
#print axioms mixedQuotient
#print axioms recoverFirst
end SexticPencil
