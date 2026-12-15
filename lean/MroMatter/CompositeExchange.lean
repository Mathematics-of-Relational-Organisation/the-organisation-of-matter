import Mathlib.Tactic

/-!
# Matched composite exchange

For Volume VII, Proposition 2.4, `one_site_survival` simplifies the survival
probability for k = 3 given the overlap 1/9 after a full one-site swap.
The text derives that overlap and the logarithmic gap for general k.
The other identities include a partial trace with given coefficients,
an involutive permutation of core indices and a relabelling of boundary
indices, as well as finite comparisons of readings.
-/

namespace DistinctionsDynamics.CompositeExchange
noncomputable section

open Complex

variable {ι κ : Type*}

/-- Entries of the product kernel after left multiplication by u + i w G. -/
def left (v : Equiv.Perm ι) (q : Equiv.Perm κ)
    (g : ι → ι → ℂ) (s : κ → κ → ℂ) (u w : ℝ) (i j : ι) (a b : κ) : ℂ :=
  u * (g i j * s a b) + I * w * (g (v i) j * s (q a) b)

/-- Trace over the first factor after right multiplication by the adjoint. -/
def reduced [Fintype ι] (v : Equiv.Perm ι) (q : Equiv.Perm κ)
    (g : ι → ι → ℂ) (s : κ → κ → ℂ) (u w : ℝ) (a b : κ) : ℂ :=
  ∑ i, (u * left v q g s u w i i a b -
    I * w * left v q g s u w i (v i) a (q b))

/-- Factorisation of the expectation of the joint permutation. -/
theorem joint_weight [Fintype ι] [Fintype κ]
    (v : Equiv.Perm ι) (q : Equiv.Perm κ)
    (g : ι → ι → ℂ) (s : κ → κ → ℂ) :
    (∑ i, ∑ a, g (v i) i * s (q a) a) =
    (∑ i, g (v i) i) * (∑ a, s (q a) a) := by
  rw [Finset.sum_mul]
  simp only [Finset.mul_sum]

/-- Reduced exchange in finite indices. Only the first permutation needs to be
involutive for this version, where q b denotes the right index of the adjoint. -/
theorem trace_exchange [Fintype ι] (v : Equiv.Perm ι) (q : Equiv.Perm κ)
    (hv : Function.Involutive v) (g : ι → ι → ℂ) (s : κ → κ → ℂ)
    (hg : (∑ i, g i i) = 1) (u w : ℝ) (a b : κ) :
    reduced v q g s u w a b =
      (u : ℂ)^2 * s a b + (w : ℂ)^2 * s (q a) (q b) +
      I * u * w * (∑ i, g (v i) i) * (s (q a) b - s a (q b)) := by
  have diag : (∑ i, g (v i) (v i)) = 1 := (Equiv.sum_comp v (fun i ↦ g i i)).trans hg
  have cross : (∑ i, g i (v i)) = ∑ i, g (v i) i := by
    simpa only [hv _] using Equiv.sum_comp v (fun i ↦ g (v i) i)
  unfold reduced
  calc
    _ = ∑ i, (g i i * ((u : ℂ)^2 * s a b) +
        g (v i) (v i) * ((w : ℂ)^2 * s (q a) (q b)) +
        (g (v i) i * (I * u * w * s (q a) b) -
         g i (v i) * (I * u * w * s a (q b)))) := by
      apply Finset.sum_congr rfl
      intro i _
      unfold left
      have h : I * I = (-1 : ℂ) := I_mul_I
      linear_combination -((w : ℂ)^2 * g (v i) (v i) * s (q a) (q b)) * h
    _ = _ := by
      simp only [Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.sum_mul,
        hg, diag, cross]
      ring

/-- The replacement defect, expressed in terms of a single pair of
cosine and sine readings. The retained factor uses the double angle. -/
theorem replacement (r c d : ℝ) :
    ((c : ℂ)^2 - d^2 + I * r * (2*c*d)) -
      ((c : ℂ) + I * r * d)^2 = - (1 - (r : ℂ)^2)*d^2 := by
  have h : I * I = (-1 : ℂ) := I_mul_I
  linear_combination -((r : ℂ)^2 * (d : ℂ)^2) * h

/-- Squared separation deduced from the local readings and the double angle. -/
theorem distance_identity (x a b r c d : ℝ) (h : c^2 + d^2 = 1) :
    (x*c)^2 + ((a-b)*c)^2 + (r*x*a*d)^2 =
    x^2+(a-b)^2 - (x^2+(a-b)^2-(r*x*a)^2)*d^2 := by
  linear_combination (x^2+(a-b)^2) * h

theorem contraction (x a b r c d : ℝ) (h : c^2 + d^2 = 1)
    (hr : (r*a)^2 ≤ 1) :
    (x*c)^2 + ((a-b)*c)^2 + (r*x*a*d)^2 ≤ x^2 + (a-b)^2 := by
  rw [distance_identity x a b r c d h]
  apply sub_le_self
  apply mul_nonneg _ (sq_nonneg d)
  nlinarith [mul_nonneg (sq_nonneg x) (sub_nonneg.mpr hr), sq_nonneg (a-b)]

theorem cost_radius (x a b r L : ℝ) :
    (x*(1-L))^2 + (b+(a-b)*L)^2 + (r*x*a)^2*L*(1-L) - (x^2+b^2) =
    (2*b*(a-b)-2*x^2+(r*x*a)^2)*L + (x^2+(a-b)^2-(r*x*a)^2)*L^2 := by
  ring

theorem opposite_readings (r a b : ℝ) :
    r*((1+a*b)/2)+r*((1+(-a)*b)/2) = r ∧
    r*((1+a*b)/2)-r*((1+(-a)*b)/2) = r*a*b := by
  constructor <;> ring

/-- The diagonal weight of a swap-invariant pattern survives the exchange.
Here the diagonal entries are those of the expanded full conjugation. -/
theorem preserved_agreement [Fintype ι] (v : Equiv.Perm ι)
    (hv : Function.Involutive v) (p : ι → ℂ) (hp : ∀ i, p (v i) = p i)
    (g : ι → ι → ℂ) (u w : ℝ) (h : u^2 + w^2 = 1) :
    (∑ i, p i * ((u : ℂ)^2 * g i i + (w : ℂ)^2 * g (v i) (v i) +
       I * u * w * (g (v i) i - g i (v i)))) = ∑ i, p i * g i i := by
  have diag : (∑ i, p i * g (v i) (v i)) = ∑ i, p i * g i i := by
    simpa only [hp] using Equiv.sum_comp v (fun i ↦ p i * g i i)
  have cross : (∑ i, p i * g (v i) i) = ∑ i, p i * g i (v i) := by
    simpa only [hp, hv _] using Equiv.sum_comp v (fun i ↦ p i * g i (v i))
  have e : (u : ℂ)^2 + (w : ℂ)^2 = 1 := by exact_mod_cast h
  calc
    _ = ∑ i, ((u : ℂ)^2 * (p i * g i i) + (w : ℂ)^2 * (p i * g (v i) (v i)) +
       I * u * w * (p i * g (v i) i - p i * g i (v i))) := by
      apply Finset.sum_congr rfl
      intro i _
      ring
    _ = _ := by
      simp only [Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum,
        diag, cross, sub_self, mul_zero, add_zero]
      rw [← add_mul, e, one_mul]

theorem one_site_survival (p : ℝ) : (1-p) + p*(1/9) = 1 - 8/9*p := by ring

/-- Weights in units of 1/48, in row-major order. -/
def first : List ℕ := [2,8,1,8,2,3,1,3,20]
def second : List ℕ := [8,2,1,2,8,3,1,3,20]
def margins (w : List ℕ) : List ℕ :=
  let a := fun i ↦ w[i]?.getD 0
  [a 0+a 1+a 2,a 3+a 4+a 5,a 6+a 7+a 8,a 0+a 3+a 6,a 1+a 4+a 7,a 2+a 5+a 8]
def same (w : List ℕ) : ℕ := w[0]?.getD 0 + w[4]?.getD 0 + w[8]?.getD 0

theorem matching_tables :
    first.Perm second ∧
    margins first = [11,13,24,11,13,24] ∧ margins second = margins first ∧
    same first = 24 ∧ same second = 36 := by
  constructor
  · exact (List.Perm.swap 8 2 [1,8,2,3,1,3,20]).trans
      ((List.Perm.swap 2 8 [3,1,3,20]).cons 1 |>.cons 2 |>.cons 8)
  · decide

/-- Coefficient cancellation in the clock comparison. -/
theorem clock_residual (p q b h : ℝ) :
    (p-q*(2*h)^2+b*(2*h)^4)-4*(p-q*h^2+b*h^4)+3*p = 12*b*h^4 := by ring

end
end DistinctionsDynamics.CompositeExchange
