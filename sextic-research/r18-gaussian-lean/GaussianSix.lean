import Mathlib.Data.ZMod.Basic

namespace GaussianSix

/-- Multiplication of residue pairs representing `a + b √r`. -/
def mul {n : ℕ} (r : ZMod n) (x y : ZMod n × ZMod n) : ZMod n × ZMod n :=
  (x.1 * y.1 + r * x.2 * y.2, x.1 * y.2 + x.2 * y.1)

/-- Natural power by repeated multiplication in the same quadratic algebra. -/
def qpow {n : ℕ} (r : ZMod n) (x : ZMod n × ZMod n) : ℕ → ZMod n × ZMod n
  | 0 => (1, 0)
  | k + 1 => mul r (qpow r x k) x

abbrev unit9 (x : ZMod 9 × ZMod 9) : Prop := x.1.val % 3 ≠ 0 ∨ x.2.val % 3 ≠ 0

abbrev axis (x : ZMod 9 × ZMod 9) : Prop :=
  x = (1,0) ∨ x = (-1,0) ∨ x = (0,1) ∨ x = (0,-1)

set_option maxRecDepth 8000
set_option maxHeartbeats 8000000

/-- A unit has sixth power on an axis. Every other sixth power is zero. -/
theorem gaussian_sixth : ∀ a b : ZMod 9,
    (axis (qpow (-1) (a,b) 6) ↔ unit9 (a,b)) ∧
    (qpow (-1) (a,b) 6 = (0,0) ↔ ¬ unit9 (a,b)) := by decide +kernel

/-- All four axis units occur as sixth powers. -/
theorem gaussian_sixth_image : ∀ u v : ZMod 9,
    (∃ a b : ZMod 9, unit9 (a,b) ∧ qpow (-1) (a,b) 6 = (u,v)) ↔ axis (u,v) := by
  intro u v
  constructor
  · rintro ⟨a,b,h,he⟩
    rw [← he]
    exact (gaussian_sixth a b).1.mpr h
  · intro h
    rcases h with h | h | h | h <;> cases h
    · exact ⟨1,0,by decide,by decide⟩
    · exact ⟨0,1,by decide,by decide⟩
    · exact ⟨1,1,by decide,by decide⟩
    · exact ⟨1,-1,by decide,by decide⟩

/-- The mod-three derivative factor is the unit indicator. -/
theorem gaussian_fifth_times_conjugate : ∀ a b : ZMod 3,
    mul (-1) (qpow (-1) (a,b) 5) (a,-b) =
      if a = 0 ∧ b = 0 then (0,0) else (1,0) := by decide +kernel

/-- At either ramified sign the real component of the sixth power counts `a` alone. -/
theorem ramified_real_sixth : ∀ a b : ZMod 9,
    (qpow 3 (a,b) 6).1 = (if a.val % 3 = 0 then 0 else 1) ∧
    (qpow (-3) (a,b) 6).1 = (if a.val % 3 = 0 then 0 else 1) := by decide +kernel

/-- Vanishing real and imaginary sums force the number of axis units to be even. -/
theorem axis_parity {rp rm ip im : ℕ} (h : rp + rm + ip + im ≤ 5)
    (hr : (rp : ZMod 9) = (rm : ZMod 9)) (hi : (ip : ZMod 9) = (im : ZMod 9)) :
    2 ∣ rp + rm + ip + im := by
  have r := congrArg ZMod.val hr
  have i := congrArg ZMod.val hi
  simp only [ZMod.val_natCast] at r i
  omega

/-- A vanishing derivative modulo three is incompatible with one through five axis units. -/
theorem axis_count_impossible {rp rm ip im : ℕ} (h : rp + rm + ip + im ≤ 5)
    (hn : 0 < rp + rm + ip + im)
    (hr : (rp : ZMod 9) = (rm : ZMod 9)) (hi : (ip : ZMod 9) = (im : ZMod 9))
    (hd : ((rp + rm + ip + im : ℕ) : ZMod 3) = 0) : False := by
  have h2 := axis_parity h hr hi
  have d := congrArg ZMod.val hd
  simp only [ZMod.val_natCast, ZMod.val_zero] at d
  omega

/-- Reduction of the real logarithmic derivative factor counts units already modulo nine. -/
theorem gaussian_fifth_times_conjugate_real_nine : ∀ a b : ZMod 9,
    (mul (-1) (qpow (-1) (a,b) 5) (a,-b)).1 =
      (if unit9 (a,b) then 1 else 0) := by decide +kernel

/-- Count indices that are units, including each repeated entry at its own index. -/
def activeCount (xs : List (ZMod 9 × ZMod 9)) : ℕ :=
  (xs.filter fun x => decide (unit9 x)).length

/-- Sum of the real derivative factors over a list, with multiplicities. -/
theorem real_derivative_sum (xs : List (ZMod 9 × ZMod 9)) :
    (xs.map (fun x => (mul (-1) (qpow (-1) x 5) (x.1,-x.2)).1)).sum =
      (activeCount xs : ZMod 9) := by
  induction xs with
  | nil => rfl
  | cons x xs ih =>
    obtain ⟨a,b⟩ := x
    simp only [List.map_cons, List.sum_cons, ih, gaussian_fifth_times_conjugate_real_nine]
    by_cases h : unit9 (a,b) <;> simp [h, activeCount, add_comm]

/-- One through eight active terms cannot have vanishing total real derivative. -/
theorem no_real_derivative_zero_of_count_le_eight (xs : List (ZMod 9 × ZMod 9))
    (hp : 0 < activeCount xs) (hn : activeCount xs ≤ 8) :
    (xs.map (fun x => (mul (-1) (qpow (-1) x 5) (x.1,-x.2)).1)).sum ≠ 0 := by
  rw [real_derivative_sum]
  intro h
  have hh := congrArg ZMod.val h
  simp only [ZMod.val_natCast, ZMod.val_zero] at hh
  omega

/-- With at most eight slots, a single unit already forces a nonzero sum. -/
theorem no_real_derivative_zero_of_length_le_eight (xs : List (ZMod 9 × ZMod 9))
    (hle : xs.length ≤ 8) (ha : ∃ x ∈ xs, unit9 x) :
    (xs.map (fun x => (mul (-1) (qpow (-1) x 5) (x.1,-x.2)).1)).sum ≠ 0 := by
  apply no_real_derivative_zero_of_count_le_eight
  · rcases ha with ⟨x,hx,hu⟩
    have hx' : x ∈ xs.filter (fun v => decide (unit9 v)) := List.mem_filter.mpr ⟨hx, by simpa using hu⟩
    exact List.length_pos_of_mem hx'
  · exact le_trans (List.length_filter_le ..) hle

#print axioms gaussian_fifth_times_conjugate_real_nine
#print axioms real_derivative_sum
#print axioms no_real_derivative_zero_of_count_le_eight
#print axioms no_real_derivative_zero_of_length_le_eight

#print axioms gaussian_sixth
#print axioms gaussian_sixth_image
#print axioms gaussian_fifth_times_conjugate
#print axioms ramified_real_sixth
#print axioms axis_parity
#print axioms axis_count_impossible

end GaussianSix
