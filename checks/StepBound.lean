import Std

/-! Arithmetic for the one-step regression bound.
For a step after index j, set a = j*(n-j), b = n^2 - 1.
The residual mean square is (a*b - 3*a^2)/(n^2*b).
All inequalities below have positive denominators cleared. -/
namespace StepBound

theorem square_nonneg (u : Int) : 0 ≤ u*u := by
  rcases Int.le_total 0 u with h | h
  · exact Int.mul_nonneg h h
  · have hh : 0 ≤ -u := by omega
    have eq : (-u)*(-u) = u*u := by grind
    rw [← eq]
    exact Int.mul_nonneg hh hh

theorem bound_identity (a b : Int) :
    b*b - 12*(a*b-3*a*a) = (b-6*a)*(b-6*a) := by
  grind

theorem sharp_bound (a b : Int) :
    12*(a*b-3*a*a) ≤ b*b := by
  have h := square_nonneg (b-6*a)
  rw [← bound_identity] at h
  omega

theorem equality_case (a b : Int) :
    12*(a*b-3*a*a) = b*b ↔ b = 6*a := by
  have h := bound_identity a b
  constructor
  · intro heq
    have hz : (b-6*a)*(b-6*a) = 0 := by omega
    have := Int.mul_eq_zero.mp hz
    omega
  · intro h'
    subst b
    grind

theorem finite_bound (j n : Int) (hn : 2 ≤ n) :
    let a := j*(n-j)
    let b := n*n-1
    12*(a*b-3*a*a) < n*n*b := by
  dsimp
  have h := sharp_bound (j*(n-j)) (n*n-1)
  have h1 := Int.mul_le_mul_of_nonneg_right hn (show 0 ≤ n by omega)
  have h2 : (n*n-1)*(n*n-1) = n*n*(n*n-1) - (n*n-1) := by grind
  omega

#print axioms sharp_bound
#print axioms equality_case
#print axioms finite_bound
end StepBound

