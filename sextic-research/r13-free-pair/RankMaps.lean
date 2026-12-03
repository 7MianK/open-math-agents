import Mathlib

/-! Algebraic identities for the two Mordell points in the free-pair rank argument.
The local and global descent arguments are given separately in rank.md. -/

namespace SexticFreePair

theorem factor (u v : ℚ) :
    u^6 + v^6 = (u^2 + v^2) * (u^4 - u^2*v^2 + v^4) := by ring

theorem points (u v w N : ℚ) (hu : u ≠ 0) (hv : v ≠ 0)
    (h : u^6 + v^6 = N*w^6) :
    (N^2*(w/v)^3)^2 = (N*(u/v)^2)^3 + N^3 ∧
    (N^2*(w/u)^3)^2 = (N*(v/u)^2)^3 + N^3 := by
  constructor
  · field_simp
    linear_combination -N^3*h
  · field_simp
    linear_combination -N^3*h

theorem xCharacter (u v w N : ℚ) (hv : v ≠ 0) (hw : w ≠ 0)
    (h : u^6 + v^6 = N*w^6) :
    N*(u/v)^2 + N = ((u^2+v^2)/(w^3*v))^2*(u^4-u^2*v^2+v^4) := by
  have hn : N = (u^6+v^6)/w^6 := by
    apply (eq_div_iff (pow_ne_zero 6 hw)).2
    exact h.symm
  rw [hn]
  field_simp
  ring

theorem quarticMap (r k : ℚ) (h : k^2 = r^4-r^2+1) :
    (r*k)^2 = (r^2)^3-(r^2)^2+r^2 := by
  linear_combination r^2*h

theorem secondCharacter {K : Type*} [Field K] (r θ : K) (hr : r ≠ 0)
    (hθ : θ^2-θ+1=0) :
    (r^2-θ)*(1/r^2-θ) = -θ*(r^4-r^2+1)/r^2 := by
  field_simp
  linear_combination r^2*hθ

#print axioms points
#print axioms xCharacter
#print axioms secondCharacter
end SexticFreePair
