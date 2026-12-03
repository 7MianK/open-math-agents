import Mathlib

namespace Sextic.RamifiedFive

private abbrev R := ZMod 25

/-- Four homogeneous coordinates of the third tangent intersection, reduced
after dividing A and F by the 5-adic unit B. -/
def coordinates (r m n : R) : List R :=
  let x := (r+1)^2
  let y := -r^2
  let z := (-1 : R)
  let a := -(m*y^3+n*z^3)
  let b := m*x^2*y
  let c := n*x^2*z
  let g := a^3+b^3+c^3
  let j := 3*(x*a^2+y*b^2+z*c^2)
  [g*x-j*a, g*y-j*b, g*z-j*c, g]

def parityClash (r m n : R) : Prop :=
  (coordinates r m n).any (fun h => h.val % 5 != 0) = true ∧
  (coordinates r m n).any (fun h => h.val != 0 && h.val % 5 == 0) = true

instance (r m n : R) : Decidable (parityClash r m n) := by unfold parityClash; infer_instance

set_option maxRecDepth 16000
set_option synthInstance.maxSize 512
set_option maxHeartbeats 800000

theorem every_primitive_direction :
    ∀ m n : R, (m.val % 5 ≠ 0 ∨ n.val % 5 ≠ 0) →
    parityClash 11 m n ∧ parityClash 16 m n := by
  decide +kernel

end Sextic.RamifiedFive
