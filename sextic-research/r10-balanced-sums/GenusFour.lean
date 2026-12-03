import Mathlib

namespace BalancedSixthPowers

def quadratic (a b : ℚ) := a^2+a*b+b^2
def product (a b : ℚ) := a*b*(a+b)
def vandermonde (a b : ℚ) := (a-b)*(2*a+b)*(a+2*b)
def total (a b : ℚ) := a^6+b^6+(a+b)^6

theorem norm_equations (a b : ℚ) :
    2*quadratic a b ^ 3+3*product a b ^ 2 = total a b ∧
    vandermonde a b ^ 2 = 4*quadratic a b ^ 3-27*product a b ^ 2 := by
  constructor <;> simp only [quadratic, product, vandermonde, total] <;> ring

theorem two_mordell_images (a b : ℚ) :
    (18 * product a b)^2 = (-6 * quadratic a b)^3+108*total a b ∧
    (22 * vandermonde a b)^2 = (22 * quadratic a b)^3-4356*total a b := by
  constructor <;> simp only [quadratic, product, vandermonde, total] <;> ring

theorem rectangular_model (u v d n : ℚ) (hv : v ≠ 0)
    (h : 2*u^3+3*v^2 = n) (j : d^2 = 4*u^3-27*v^2) :
    2*((d/v)^2+27)^2*((d/v)^2+33) = n*(2*u/v)^6 := by
  field_simp
  rw [j, ← h]
  ring

theorem roots_factor (a b t : ℚ) :
    t^3-quadratic a b*t+product a b=(t-a)*(t-b)*(t+a+b) := by
  unfold quadratic product
  ring

#print axioms norm_equations
#print axioms rectangular_model
end BalancedSixthPowers
