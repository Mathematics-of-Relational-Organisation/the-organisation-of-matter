import DistinctionsDynamics.ProcessSelection

/-! # Finite recorded-transfer recursion and first-exit accounting

This module formalizes the scalar finite process obtained **after** the matrix
record-law calculation in Volume VII, Theorem 6.1. The schedule is supplied.
The theorems do not select a schedule, prove the matrix realization, identify
a physical clock, or assert availability of infinitely many ready memories.

In particular, the analytic fixed-pulse asymptotics are not formalized here.
The finite correction-product identity proved below is the exact algebraic
ingredient used in their separate analytic proof.
-/

namespace DistinctionsDynamics.RecordedTransfer

open scoped BigOperators

/-- Unread shell bias, with zero-based round indexing. -/
def bias (a : ℕ → ℝ) : ℕ → ℝ
  | 0 => 1
  | n + 1 => (1 - 2 * a n) * bias a n

/-- Probability of the all-zero record prefix, i.e. no first exit yet. -/
def survival (a : ℕ → ℝ) : ℕ → ℝ
  | 0 => 1
  | n + 1 => (1 - a n) * survival a n

/-- Unread probability of shell label one. This is not the first-exit CDF. -/
noncomputable def population (a : ℕ → ℝ) (n : ℕ) : ℝ := (1 - bias a n) / 2

/-- Probability that the first exit is in zero-based round `n`. -/
def firstExit (a : ℕ → ℝ) (n : ℕ) : ℝ := a n * survival a n

/-- Exact finite correction between squared survival and unread bias. -/
noncomputable def correction (a : ℕ → ℝ) (n : ℕ) : ℝ :=
  ∏ j ∈ Finset.range n, (1 + (a j) ^ 2 / (1 - 2 * a j))

@[simp] theorem bias_zero (a : ℕ → ℝ) : bias a 0 = 1 := rfl

@[simp] theorem survival_zero (a : ℕ → ℝ) : survival a 0 = 1 := rfl

@[simp] theorem population_zero (a : ℕ → ℝ) : population a 0 = 0 := by
  simp [population]

theorem bias_eq_product (a : ℕ → ℝ) (n : ℕ) :
    bias a n = ∏ j ∈ Finset.range n, (1 - 2 * a j) := by
  induction n with
  | zero => simp [bias]
  | succ n ih => simp [bias, Finset.prod_range_succ, ih, mul_comm]

theorem survival_eq_product (a : ℕ → ℝ) (n : ℕ) :
    survival a n = ∏ j ∈ Finset.range n, (1 - a j) := by
  induction n with
  | zero => simp [survival]
  | succ n ih => simp [survival, Finset.prod_range_succ, ih, mul_comm]

/-- The unread recursion is a symmetric binary transition, not an absorbing
first-exit recursion. -/
theorem population_succ (a : ℕ → ℝ) (n : ℕ) :
    population a (n + 1) =
      a n + (1 - 2 * a n) * population a n := by
  simp only [population, bias]
  ring

theorem population_succ_markov (a : ℕ → ℝ) (n : ℕ) :
    population a (n + 1) =
      (1 - population a n) * a n + population a n * (1 - a n) := by
  rw [population_succ]
  ring

theorem survival_sub_succ (a : ℕ → ℝ) (n : ℕ) :
    survival a n - survival a (n + 1) = firstExit a n := by
  simp only [survival, firstExit]
  ring

/-- The disjoint finite first-exit alternatives plus the surviving prefix
have total mass one. No infinite sample space is required. -/
theorem firstExit_sum_add_survival (a : ℕ → ℝ) (n : ℕ) :
    (∑ j ∈ Finset.range n, firstExit a j) + survival a n = 1 := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [Finset.sum_range_succ]
    have h := survival_sub_succ a n
    linarith

/-- The finite tail-sum identity for the first-exit round truncated at `n`.
Only the displayed `n` rounds enter either side. -/
theorem truncated_firstExit_mean (a : ℕ → ℝ) (n : ℕ) :
    (∑ j ∈ Finset.range n, ((j + 1 : ℕ) : ℝ) * firstExit a j) +
        (n : ℝ) * survival a n =
      ∑ j ∈ Finset.range n, survival a j := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [Finset.sum_range_succ, Finset.sum_range_succ, Nat.cast_add, Nat.cast_one]
    have h := survival_sub_succ a n
    nlinarith

/-- Volume VII, §6.2 after Theorem 6.2, following the convention in Volume IV, §6.2.
If no exit occurs in `n` observed rounds, its censored index is `n+1`. -/
theorem censored_firstExit_mean (a : ℕ → ℝ) (n : ℕ) :
    (∑ j ∈ Finset.range n, ((j + 1 : ℕ) : ℝ) * firstExit a j) +
        ((n + 1 : ℕ) : ℝ) * survival a n =
      ∑ j ∈ Finset.range (n + 1), survival a j := by
  rw [Finset.sum_range_succ, Nat.cast_add, Nat.cast_one]
  have h := truncated_firstExit_mean a n
  nlinarith

theorem survival_bounds (a : ℕ → ℝ)
    (ha : ∀ j, 0 ≤ a j ∧ a j ≤ 1) (n : ℕ) :
    0 ≤ survival a n ∧ survival a n ≤ 1 := by
  induction n with
  | zero => simp
  | succ n ih =>
    constructor
    · exact mul_nonneg (by linarith [(ha n).2]) ih.1
    · calc
        survival a (n + 1) = (1 - a n) * survival a n := rfl
        _ ≤ 1 * survival a n := mul_le_mul_of_nonneg_right (by linarith [(ha n).1]) ih.1
        _ ≤ 1 := by simpa using ih.2

theorem survival_antitone (a : ℕ → ℝ)
    (ha : ∀ j, 0 ≤ a j ∧ a j ≤ 1) : Antitone (survival a) := by
  apply antitone_nat_of_succ_le
  intro n
  have hn := (survival_bounds a ha n).1
  change (1 - a n) * survival a n ≤ survival a n
  nlinarith [(ha n).1]

theorem firstExit_nonneg (a : ℕ → ℝ)
    (ha : ∀ j, 0 ≤ a j ∧ a j ≤ 1) (n : ℕ) : 0 ≤ firstExit a n :=
  mul_nonneg (ha n).1 (survival_bounds a ha n).1

theorem firstExit_partial_sum_bounds (a : ℕ → ℝ)
    (ha : ∀ j, 0 ≤ a j ∧ a j ≤ 1) (n : ℕ) :
    0 ≤ (∑ j ∈ Finset.range n, firstExit a j) ∧
      (∑ j ∈ Finset.range n, firstExit a j) ≤ 1 := by
  have h := firstExit_sum_add_survival a n
  have hs := survival_bounds a ha n
  constructor <;> linarith

theorem bias_bounds (a : ℕ → ℝ)
    (ha : ∀ j, 0 ≤ a j ∧ a j ≤ 1 / 2) (n : ℕ) :
    0 ≤ bias a n ∧ bias a n ≤ 1 := by
  induction n with
  | zero => simp
  | succ n ih =>
    constructor
    · exact mul_nonneg (by linarith [(ha n).2]) ih.1
    · calc
        bias a (n + 1) = (1 - 2 * a n) * bias a n := rfl
        _ ≤ 1 * bias a n := mul_le_mul_of_nonneg_right (by linarith [(ha n).1]) ih.1
        _ ≤ 1 := by simpa using ih.2

theorem bias_pos (a : ℕ → ℝ) (ha : ∀ j, a j < 1 / 2) (n : ℕ) :
    0 < bias a n := by
  induction n with
  | zero => simp
  | succ n ih => exact mul_pos (by linarith [ha n]) ih

theorem bias_antitone (a : ℕ → ℝ)
    (ha : ∀ j, 0 ≤ a j ∧ a j ≤ 1 / 2) : Antitone (bias a) := by
  apply antitone_nat_of_succ_le
  intro n
  have hn := (bias_bounds a ha n).1
  change (1 - 2 * a n) * bias a n ≤ bias a n
  nlinarith [(ha n).1]

theorem population_bounds (a : ℕ → ℝ)
    (ha : ∀ j, 0 ≤ a j ∧ a j ≤ 1 / 2) (n : ℕ) :
    0 ≤ population a n ∧ population a n ≤ 1 / 2 := by
  have h := bias_bounds a ha n
  constructor <;> simp only [population] <;> linarith

/-- The unread marginal is a probability for the full admissible hazard
range `[0,1]`, including protocols whose bias changes sign. -/
theorem population_probability_bounds (a : ℕ → ℝ)
    (ha : ∀ j, 0 ≤ a j ∧ a j ≤ 1) (n : ℕ) :
    0 ≤ population a n ∧ population a n ≤ 1 := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [population_succ_markov]
    have h₁ := mul_nonneg (show 0 ≤ 1 - population a n by linarith) (ha n).1
    have h₂ := mul_nonneg ih.1 (show 0 ≤ 1 - a n by linarith [(ha n).2])
    have h₃ := mul_nonneg (show 0 ≤ 1 - population a n by linarith)
      (show 0 ≤ 1 - a n by linarith [(ha n).2])
    have h₄ := mul_nonneg ih.1 (ha n).1
    constructor <;> nlinarith

/-- A shell can return after an earlier exit. Its present label-one
probability is bounded by the cumulative first-exit probability. -/
theorem population_le_firstExit_sum (a : ℕ → ℝ)
    (ha : ∀ j, 0 ≤ a j ∧ a j ≤ 1) (n : ℕ) :
    population a n ≤ ∑ j ∈ Finset.range n, firstExit a j := by
  have hbound : ∀ m, population a m + survival a m ≤ 1 := by
    intro m
    induction m with
    | zero => simp
    | succ m ih =>
      have hp := (population_probability_bounds a ha m).1
      have h₁ := mul_nonneg (show 0 ≤ 1 - a m by linarith [(ha m).2])
        (show 0 ≤ 1 - population a m - survival a m by linarith)
      have h₂ := mul_nonneg (ha m).1 hp
      rw [population_succ_markov, survival]
      nlinarith
  have hs := firstExit_sum_add_survival a n
  linarith [hbound n]

theorem population_monotone (a : ℕ → ℝ)
    (ha : ∀ j, 0 ≤ a j ∧ a j ≤ 1 / 2) : Monotone (population a) := by
  intro m n hmn
  have h := bias_antitone a ha hmn
  simp only [population]
  linarith

/-- Exact one-round evolution of the difference; this supplies a finite
comparison without any limiting or small-angle approximation. -/
theorem survival_square_sub_bias_succ (a : ℕ → ℝ) (n : ℕ) :
    survival a (n + 1) ^ 2 - bias a (n + 1) =
      (1 - 2 * a n) * (survival a n ^ 2 - bias a n) +
        (a n) ^ 2 * survival a n ^ 2 := by
  simp only [survival, bias]
  ring

theorem bias_le_survival_square (a : ℕ → ℝ)
    (ha : ∀ j, a j ≤ 1 / 2) (n : ℕ) : bias a n ≤ survival a n ^ 2 := by
  induction n with
  | zero => simp
  | succ n ih =>
    have hmul := mul_nonneg (show 0 ≤ 1 - 2 * a n by linarith [ha n])
      (show 0 ≤ survival a n ^ 2 - bias a n by linarith)
    have hsq := mul_nonneg (sq_nonneg (a n)) (sq_nonneg (survival a n))
    have heq := survival_square_sub_bias_succ a n
    linarith

theorem correction_succ (a : ℕ → ℝ) (n : ℕ) :
    correction a (n + 1) = correction a n *
      (1 + (a n) ^ 2 / (1 - 2 * a n)) := by
  simp only [correction, Finset.prod_range_succ]

/-- The exact finite product invariant used in the analytic survival estimate.
The strict bound excludes division by a zero bias factor. -/
theorem survival_square_eq_bias_mul_correction (a : ℕ → ℝ)
    (ha : ∀ j, a j < 1 / 2) (n : ℕ) :
    survival a n ^ 2 = bias a n * correction a n := by
  induction n with
  | zero => simp [correction]
  | succ n ih =>
    have hden : 1 - 2 * a n ≠ 0 := by linarith [ha n]
    have hid : (1 - a n) ^ 2 =
        (1 - 2 * a n) * (1 + (a n) ^ 2 / (1 - 2 * a n)) := by
      rw [mul_add, mul_one, ← mul_div_assoc, mul_div_cancel_left₀ _ hden]
      ring
    calc
      survival a (n + 1) ^ 2 = (1 - a n) ^ 2 * survival a n ^ 2 := by
        rw [survival, mul_pow]
      _ = ((1 - 2 * a n) * (1 + (a n) ^ 2 / (1 - 2 * a n))) *
          (bias a n * correction a n) := by rw [hid, ih]
      _ = bias a (n + 1) * correction a (n + 1) := by
        rw [bias, correction_succ]
        ring

theorem correction_one_le (a : ℕ → ℝ) (ha : ∀ j, a j < 1 / 2) (n : ℕ) :
    1 ≤ correction a n := by
  induction n with
  | zero => simp [correction]
  | succ n ih =>
    have hf : 1 ≤ 1 + (a n) ^ 2 / (1 - 2 * a n) := by
      have := div_nonneg (sq_nonneg (a n)) (show 0 ≤ 1 - 2 * a n by linarith [ha n])
      linarith
    rw [correction_succ]
    nlinarith

theorem correction_monotone (a : ℕ → ℝ) (ha : ∀ j, a j < 1 / 2) :
    Monotone (correction a) := by
  apply monotone_nat_of_le_succ
  intro n
  have hc := correction_one_le a ha n
  have hd := div_nonneg (sq_nonneg (a n))
    (show 0 ≤ 1 - 2 * a n by linarith [ha n])
  rw [correction_succ]
  nlinarith

theorem survival_square_div_bias (a : ℕ → ℝ)
    (ha : ∀ j, a j < 1 / 2) (n : ℕ) :
    survival a n ^ 2 / bias a n = correction a n := by
  rw [survival_square_eq_bias_mul_correction a ha n]
  exact mul_div_cancel_left₀ _ (ne_of_gt (bias_pos a ha n))

theorem survival_square_div_bias_monotone (a : ℕ → ℝ)
    (ha : ∀ j, a j < 1 / 2) :
    Monotone (fun n => survival a n ^ 2 / bias a n) := by
  simpa only [survival_square_div_bias a ha] using correction_monotone a ha

theorem constant_bias (a : ℝ) (n : ℕ) : bias (fun _ => a) n = (1 - 2 * a) ^ n := by
  rw [bias_eq_product]
  simp

theorem constant_survival (a : ℝ) (n : ℕ) : survival (fun _ => a) n = (1 - a) ^ n := by
  rw [survival_eq_product]
  simp

theorem constant_firstExit (a : ℝ) (n : ℕ) :
    firstExit (fun _ => a) n = a * (1 - a) ^ n := by
  rw [firstExit, constant_survival]

/-- Native distinction gap as a function of the unread bias. -/
noncomputable def nativeGap (x : ℝ) : ℝ :=
  Real.log ((1 + x / 2) / (1 - x / 2))

/-- The phase-independent flip probability in Volume VII, Theorem 6.1. -/
noncomputable def nativeHazard (t x : ℝ) : ℝ :=
  (3 / 4 : ℝ) * Real.sin (t * nativeGap x / 2) ^ 2

@[simp] theorem nativeGap_zero : nativeGap 0 = 0 := by simp [nativeGap]

@[simp] theorem nativeHazard_zero_bias (t : ℝ) : nativeHazard t 0 = 0 := by
  simp [nativeHazard]

@[simp] theorem nativeHazard_zero_extent (x : ℝ) : nativeHazard 0 x = 0 := by
  simp [nativeHazard]

theorem nativeHazard_nonneg (t x : ℝ) : 0 ≤ nativeHazard t x := by
  unfold nativeHazard
  positivity

theorem nativeHazard_le (t x : ℝ) : nativeHazard t x ≤ 3 / 4 := by
  unfold nativeHazard
  have h := Real.sin_sq_le_one (t * nativeGap x / 2)
  nlinarith

/-- At an exactly balanced unread marginal the recomputed native hazard is
zero, even when conditional branches would have nonzero slopes. -/
theorem balanced_unread_is_fixed (t : ℝ) :
    nativeHazard t 0 + (1 - 2 * nativeHazard t 0) * (1 / 2 : ℝ) = 1 / 2 := by
  simp

/-- The numerator and denominator of the native logarithm stay positive on
every admissible unread bias, including both sharp endpoints. -/
theorem nativeGap_arguments_pos {x : ℝ} (hx : -1 ≤ x ∧ x ≤ 1) :
    0 < 1 + x / 2 ∧ 0 < 1 - x / 2 := by
  constructor <;> linarith [hx.1, hx.2]

/-- A deliberately elementary uniform bound, sufficient for the finite
small-pulse positivity theorem. The analytic note uses sharper constants. -/
theorem nativeGap_bounds {x : ℝ} (hx : 0 ≤ x ∧ x ≤ 1) :
    0 ≤ nativeGap x ∧ nativeGap x ≤ (3 / 2 : ℝ) * x := by
  have hp : 0 < 1 + x / 2 := by linarith [hx.1]
  have hm : 0 < 1 - x / 2 := by linarith [hx.2]
  have hratio : 1 ≤ (1 + x / 2) / (1 - x / 2) := by
    apply (le_div_iff₀ hm).2
    linarith [hx.1]
  refine ⟨Real.log_nonneg hratio, ?_⟩
  have hplus := Real.log_le_sub_one_of_pos hp
  have hminus := Real.log_le_sub_one_of_pos (inv_pos.mpr hm)
  rw [Real.log_inv] at hminus
  have hquad := mul_nonneg hx.1 (show 0 ≤ 1 - x by linarith [hx.2])
  have hinv : (1 - x / 2)⁻¹ ≤ 1 + x := by
    apply (mul_le_mul_iff_left₀ hm).mp
    rw [inv_mul_cancel₀ (ne_of_gt hm)]
    nlinarith
  unfold nativeGap
  rw [Real.log_div (ne_of_gt hp) (ne_of_gt hm)]
  linarith

/-- For extents in `[0,1]`, the actual logarithmic/trigonometric hazard is
uniformly below one half whenever the incoming bias belongs to `[0,1]`. -/
theorem nativeHazard_small_extent_bound {t x : ℝ}
    (ht : 0 ≤ t ∧ t ≤ 1) (hx : 0 ≤ x ∧ x ≤ 1) :
    nativeHazard t x ≤ (27 / 64 : ℝ) * x ^ 2 := by
  have hk := nativeGap_bounds hx
  have htx : 0 ≤ t * nativeGap x / 2 :=
    div_nonneg (mul_nonneg ht.1 hk.1) (by norm_num)
  have htg : t * nativeGap x ≤ nativeGap x := by
    nlinarith [ht.1, ht.2, hk.1]
  have hangle : t * nativeGap x / 2 ≤ (3 / 4 : ℝ) * x := by linarith [hk.2]
  have hsquare : (t * nativeGap x / 2) ^ 2 ≤ ((3 / 4 : ℝ) * x) ^ 2 := by
    exact pow_le_pow_left₀ htx hangle 2
  have hsin := Real.sin_sq_le_sq (x := t * nativeGap x / 2)
  unfold nativeHazard
  nlinarith

/-- The actual native bias recursion at the explicitly supplied extents. -/
noncomputable def nativeBias (t : ℕ → ℝ) : ℕ → ℝ
  | 0 => 1
  | n + 1 => (1 - 2 * nativeHazard (t n) (nativeBias t n)) * nativeBias t n

/-- The hazard sequence computed from the unread native recursion. -/
noncomputable def nativeRates (t : ℕ → ℝ) (n : ℕ) : ℝ :=
  nativeHazard (t n) (nativeBias t n)

theorem nativeBias_eq_bias (t : ℕ → ℝ) (n : ℕ) :
    nativeBias t n = bias (nativeRates t) n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    change (1 - 2 * nativeRates t n) * nativeBias t n =
      (1 - 2 * nativeRates t n) * bias (nativeRates t) n
    rw [ih]

theorem nativeRates_probability_bounds (t : ℕ → ℝ) (n : ℕ) :
    0 ≤ nativeRates t n ∧ nativeRates t n ≤ 1 := by
  have hn := nativeHazard_nonneg (t n) (nativeBias t n)
  have hu := nativeHazard_le (t n) (nativeBias t n)
  constructor <;> dsimp [nativeRates] <;> linarith

/-- Arbitrary specified extents still keep the unread marginal in the state
space; no faithfulness assumption is inserted into the recursion. -/
theorem nativeBias_state_bounds (t : ℕ → ℝ) (n : ℕ) :
    -1 ≤ nativeBias t n ∧ nativeBias t n ≤ 1 := by
  have hp := population_probability_bounds (nativeRates t)
    (nativeRates_probability_bounds t) n
  rw [nativeBias_eq_bias]
  simp only [population] at hp
  constructor <;> linarith [hp.1, hp.2]

theorem nativeBias_small_extent_bounds (t : ℕ → ℝ)
    (ht : ∀ n, 0 ≤ t n ∧ t n ≤ 1) (n : ℕ) :
    0 < nativeBias t n ∧ nativeBias t n ≤ 1 := by
  induction n with
  | zero => simp [nativeBias]
  | succ n ih =>
    have ha := nativeHazard_small_extent_bound (ht n) ⟨le_of_lt ih.1, ih.2⟩
    have hn := nativeHazard_nonneg (t n) (nativeBias t n)
    have hsq : nativeBias t n ^ 2 ≤ 1 := by nlinarith [ih.1, ih.2]
    have hlt : nativeHazard (t n) (nativeBias t n) < 1 / 2 := by nlinarith
    constructor
    · exact mul_pos (by linarith) ih.1
    · change (1 - 2 * nativeHazard (t n) (nativeBias t n)) * nativeBias t n ≤ 1
      nlinarith

theorem nativeRates_small_extent_bound (t : ℕ → ℝ)
    (ht : ∀ n, 0 ≤ t n ∧ t n ≤ 1) (n : ℕ) : nativeRates t n < 1 / 2 := by
  have hx := nativeBias_small_extent_bounds t ht n
  have ha := nativeHazard_small_extent_bound (ht n) ⟨le_of_lt hx.1, hx.2⟩
  have hsq : nativeBias t n ^ 2 ≤ 1 := by nlinarith [hx.1, hx.2]
  dsimp [nativeRates]
  nlinarith

/-- The finite product correction applies to the actual recomputed native
recursion for every finite small-extent schedule, with no rate premise left
unproved. This does not assert an infinite-time asymptotic. -/
theorem native_survival_square_invariant (t : ℕ → ℝ)
    (ht : ∀ n, 0 ≤ t n ∧ t n ≤ 1) (n : ℕ) :
    survival (nativeRates t) n ^ 2 = nativeBias t n * correction (nativeRates t) n := by
  rw [nativeBias_eq_bias]
  exact survival_square_eq_bias_mul_correction (nativeRates t)
    (nativeRates_small_extent_bound t ht) n

end DistinctionsDynamics.RecordedTransfer
