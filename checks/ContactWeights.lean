import Std

/-! Discrete parts of the local-to-global comparison, with no external
axioms on resolution, estimates for primes or asymptotic analysis. -/
namespace ContactWeights

variable {ι : Type}
abbrev Orders (ι : Type) := ι → Nat
abbrev Component (ι : Type) := Orders ι × Nat

def add (u v : Orders ι) : Orders ι := fun i => u i + v i
def zero : Orders ι := fun _ => 0

def orders : List (Component ι) → Orders ι
  | [] => zero
  | a :: xs => add a.1 (orders xs)

def cost : List (Component ι) → Nat
  | [] => 0
  | a :: xs => a.2 + cost xs

-- Each contact of order k is represented by k copies in the list.
-- A/B is the exponent after clearing denominators.
theorem gap (w : Orders ι → Nat) (w0 : w zero = 0)
    (sub : ∀ u v, w (add u v) ≤ w u + w v)
    (A B : Nat) (xs : List (Component ι))
    (each : ∀ a ∈ xs, A * w a.1 + B ≤ B * a.2) :
    A * w (orders xs) + B * xs.length ≤ B * cost xs := by
  induction xs with
  | nil => simp [orders, cost, w0]
  | cons a xs ih =>
    have h := ih (fun b hb => each b (List.mem_cons_of_mem _ hb))
    have ha := each a (by simp)
    have hw := Nat.mul_le_mul_left A (sub a.1 (orders xs))
    rw [Nat.mul_add] at hw
    simp only [orders, cost, List.length_cons, Nat.mul_add, Nat.mul_one]
    omega

theorem single (w : Orders ι → Nat) (w0 : w zero = 0)
    (sub : ∀ u v, w (add u v) ≤ w u + w v)
    (A B : Nat) (pos : 0 < B) (xs : List (Component ι))
    (each : ∀ a ∈ xs, A * w a.1 + B ≤ B * a.2)
    (tight : B * cost xs = A * w (orders xs) + B) :
    ∃ a, xs = [a] ∧ B * a.2 = A * w a.1 + B := by
  have h := gap w w0 sub A B xs each
  cases xs with
  | nil => simp [cost, orders, w0] at tight; omega
  | cons a xs =>
    cases xs with
    | nil =>
      have hz : add a.1 zero = a.1 := by funext i; simp [add, zero]
      exact ⟨a,rfl, by simpa [orders, cost, hz] using tight⟩
    | cons b ys =>
      have two : 2 ≤ (a :: b :: ys).length := by simp
      have hh := Nat.mul_le_mul_left B two
      rw [Nat.mul_two] at hh
      omega

def cap (j : Nat) (x : Orders ι) : Orders ι := fun i => min j (x i)

theorem one_more_digit (w : Orders ι → Nat) (major : ∀ u i, u i ≤ w u)
    (j : Nat) (x y : Orders ι) (h : cap (j+1) x = cap (j+1) y)
    (hx : w x = j) : x = y := by
  funext i
  have hi := congrFun h i
  have le := major x i
  simp only [cap] at hi
  omega

theorem decode (w : Orders ι → Nat) (major : ∀ u i, u i ≤ w u)
    (x : Orders ι) : cap (w x) x = x := by
  funext i
  exact Nat.min_eq_right (major x i)

#print axioms gap
#print axioms single
#print axioms one_more_digit
#print axioms decode
end ContactWeights


namespace ContactWeights
variable {ι : Type}

theorem extra_digit_cover (w : Orders ι → Nat)
    (pad : ∀ u, u ≠ zero → ∀ i, u i + 1 ≤ w u)
    (x : Orders ι) (j : Nat) (pos : 0 < j) :
    (w x = j → w (cap (j-1) x) = j) ∧
    (w (cap (j-1) x) = j → w x = j ∨ j + 1 ≤ w x) := by
  by_cases h : ∀ i, x i ≤ j - 1
  · have eq : cap (j-1) x = x := by
      funext i
      exact Nat.min_eq_right (h i)
    simp [eq]
    exact fun hx => Or.inl hx
  · have hex : ∃ i, ¬ x i ≤ j - 1 := Classical.byContradiction
      (fun hh => h fun i => Classical.byContradiction (fun h' => hh ⟨i,h'⟩))
    obtain ⟨i,hi⟩ := hex
    have ne : x ≠ zero := by
      intro hx
      simp [hx,zero] at hi
    have := pad x ne i
    omega

#print axioms extra_digit_cover
end ContactWeights


namespace CubeResidues

-- Number of lifts a + g*i, 0 <= i < k, below a prefix cut.
def liftCount (g a top : Nat) : Nat → Nat
 | 0 => 0
 | k+1 => liftCount g a top k + (if a+g*k < top then 1 else 0)

def bit (a t : Nat) := if a<t then 1 else 0

theorem full_blocks (g a q t : Nat) (ha : a<g) :
    liftCount g a (g*q+t) q = q := by
  suffices hh : ∀ i, i ≤ q → liftCount g a (g*q+t) i = i by
    exact hh q (Nat.le_refl q)
  intro i
  induction i with
  | zero => intro; rfl
  | succ i ih =>
    intro h
    have le := Nat.mul_le_mul_left g h
    rw [Nat.mul_succ] at le
    have lt : a+g*i < g*q+t := by omega
    rw [liftCount, ih (by omega), ite_eq_left lt]

theorem lift_prefix (g a q t k : Nat) (ha : a<g) (ht : t≤g) (hq : q<k) :
    liftCount g a (g*q+t) k = q + bit a t := by
  induction k with
  | zero => omega
  | succ k ih =>
    rw [liftCount]
    by_cases h : q=k
    · subst k
      rw [full_blocks g a q t ha]
      have he : a+g*q < g*q+t ↔ a<t := by omega
      simp only [he, bit]
    · have hlt : q<k := by omega
      have le := Nat.mul_le_mul_left g hlt
      change g*(q+1) ≤ _ at le
      rw [Nat.mul_succ] at le
      rw [ih hlt, ite_eq_right (by omega), Nat.add_zero]

-- Cross-multiplied conditional expectation in the proof of the
-- variance formula. r = g*k, N_r = g*q+n, e is an indicator.
theorem conditional_mean (g a q n e k : Nat) (ha : a<g) (hn : n<g)
    (he : e≤1) (hq : q<k) :
    g*k*liftCount g a (g*q+(n+e)) k + k*n =
    k*(g*bit a (n+e)) + k*(g*q+n) := by
  rw [lift_prefix g a q (n+e) k ha (by omega) hq]
  grind

def total (f : Int → Int) : Nat → Int
 | 0 => 0
 | n+1 => total f n + f n

theorem total_add (f g : Int → Int) (n : Nat) :
    total (fun x => f x + g x) n = total f n + total g n := by
  induction n with
  | zero => simp [total]
  | succ n ih => simp only [total, ih]; omega

theorem triangular (n : Nat) :
    2 * total (fun x => x) n + (n:Int) = (n:Int)*(n:Int) := by
  induction n with
  | zero => simp [total]
  | succ n ih =>
    simp only [total, Int.natCast_add, Int.cast_ofNat_Int]
    grind

theorem variance_sum (g : Nat) :
    6 * total (fun b => b*((g:Int)-b)) g + (g:Int) = (g:Int)*(g:Int)*(g:Int) := by
  induction g with
  | zero => simp [total]
  | succ g ih =>
    have eq : (fun b : Int => b*(((g+1:Nat):Int)-b)) =
              (fun b : Int => b*((g:Int)-b)+b) := by
      funext b
      simp only [Int.natCast_add, Int.natCast_one]
      grind
    rw [total,eq,total_add (fun b => b*((g:Int)-b)) (fun b => b) g]
    have ht := triangular g
    simp only [Int.natCast_add, Int.natCast_one]
    grind

#print axioms lift_prefix
#print axioms conditional_mean
#print axioms variance_sum
end CubeResidues

