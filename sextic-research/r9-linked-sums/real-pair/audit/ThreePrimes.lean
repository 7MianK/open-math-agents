import Mathlib

namespace LinkedSextic

/-- The three prime-character relations have no choice of orientation above 13. -/
theorem character_contradiction
    (s13 s61 s277 s7537 s6060928669 unitExp : ℤ)
    (orientation : s13 = 1 ∨ s13 = -1)
    (at31 : 3 ∣ unitExp + s13 + s277 + s6060928669)
    (at277 : 3 ∣ unitExp - s13 + s61 + s277 - s7537)
    (at6060928669 : 3 ∣ unitExp - s13 - s61 + s277 + s7537 - s6060928669) :
    False := by
  omega

/-- The class-number interval and the genus divisibility exclude the factor 3. -/
theorem no_three_divisor (h : ℕ) (pos : 0 < h) (genus : 16 ∣ h)
    (bound : h < 48) : ¬ 3 ∣ h := by
  omega

#print axioms character_contradiction
#print axioms no_three_divisor
end LinkedSextic
