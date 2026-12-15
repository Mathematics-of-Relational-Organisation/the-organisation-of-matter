import MroMatter.Exclusion

/-! # The manuscript's unordered exclusion diagnostic

The pre-existing certificate sums over distinct ordered pairs. This module
uses precisely `i < j`, proves the factor of two between the two operators,
and transfers the density/support consequences with that normalization.
Neither certificate is an asserted universal constraint on states.
-/

namespace DistinctionsDynamics.Exclusion

open DistinctionsCore Matrix
open scoped ComplexOrder MatrixOrder

private abbrev OrderedPair (N : ℕ) := {p : Fin N × Fin N // p.1 ≠ p.2}
private abbrev UnorderedPair (N : ℕ) := {p : Fin N × Fin N // p.1 < p.2}

private def orderedPairEquiv (N : ℕ) : OrderedPair N ≃ Bool × UnorderedPair N where
  toFun p := if h : p.1.1 < p.1.2 then (true, ⟨p.1, h⟩)
    else (false, ⟨(p.1.2, p.1.1), lt_of_le_of_ne (le_of_not_gt h) p.2.symm⟩)
  invFun p := if p.1 then ⟨p.2.1, ne_of_lt p.2.2⟩
    else ⟨(p.2.1.2, p.2.1.1), ne_of_gt p.2.2⟩
  left_inv p := by
    by_cases h : p.1.1 < p.1.2 <;> simp [h]
  right_inv p := by
    rcases p with ⟨b, p⟩
    cases b
    · simp [not_lt_of_gt p.2]
    · simp [p.2]

/-- The exact matrix sum used by manuscript D.37. -/
noncomputable def unorderedTensorExchangePenalty (N : ℕ) (α : Type*)
    [Fintype α] [DecidableEq α] : Mat (Fin N → α) :=
  exchangePenalty (fun p : {p : Fin N × Fin N // p.1 < p.2} =>
    permMat (α := α) (Equiv.swap p.1.1 p.1.2))

variable {N : ℕ} {α : Type*} [Fintype α] [DecidableEq α]

/-- Ordered and unordered diagnostics differ by exactly two, including
zero and one constituent. In quantitative certificates the spectral gap
must be rescaled by the same factor. -/
theorem tensorExchangePenalty_eq_two_unordered :
    tensorExchangePenalty N α =
      (2 : ℂ) • unorderedTensorExchangePenalty N α := by
  unfold tensorExchangePenalty unorderedTensorExchangePenalty exchangePenalty
  let f : OrderedPair N → Mat (Fin N → α) :=
    fun p => plusProj (permMat (Equiv.swap p.1.1 p.1.2))
  let g : Bool × UnorderedPair N → Mat (Fin N → α) :=
    fun p => plusProj (permMat (Equiv.swap p.2.1.1 p.2.1.2))
  have hsum := Fintype.sum_equiv (orderedPairEquiv N) f g (by
    intro p
    by_cases h : p.1.1 < p.1.2
    · simp [f, g, orderedPairEquiv, h]
    · simp [f, g, orderedPairEquiv, h, Equiv.swap_comm])
  change (∑ p, f p) = _
  rw [hsum, Fintype.sum_prod_type]
  simp only [g, Fintype.sum_bool]
  simp only [show (2 : ℂ) = 1 + 1 by norm_num, add_smul, one_smul]

theorem unorderedTensorExchangePenalty_posSemidef :
    (unorderedTensorExchangePenalty N α).PosSemidef :=
  exchangePenalty_posSemidef _
    (fun p => permMat_swap_isHermitian p.1.1 p.1.2)
    (fun p => permMat_swap_mul_self p.1.1 p.1.2)

/-- Equality of the actual positive expectations to zero is preserved
under the proved normalization, not merely asserted by a comment. -/
theorem ordered_penalty_zero_iff_unordered (ρ : State (Fin N → α)) :
    (reading ρ (tensorExchangePenalty N α)).re = 0 ↔
      (reading ρ (unorderedTensorExchangePenalty N α)).re = 0 := by
  rw [tensorExchangePenalty_eq_two_unordered, reading_smul]
  simp

/-- The gap and expectation rescale together in a quantitative bound. -/
theorem ordered_penalty_ratio_eq_unordered (ρ : State (Fin N → α)) (γ : ℝ) :
    (reading ρ (tensorExchangePenalty N α)).re / (2 * γ) =
      (reading ρ (unorderedTensorExchangePenalty N α)).re / γ := by
  rw [tensorExchangePenalty_eq_two_unordered, reading_smul]
  simpa [Complex.mul_re] using
    (mul_div_mul_left (reading ρ (unorderedTensorExchangePenalty N α)).re γ
      (by norm_num : (2 : ℝ) ≠ 0))

/-- A lower bound for the ordered operator with gap `2γ` gives the
manuscript-normalized estimate with gap `γ`. The spectral lower bound is
still an explicit hypothesis; this theorem does not derive its value. -/
theorem unordered_leakage_bound_from_ordered_gap (ρ : State (Fin N → α))
    (P : Mat (Fin N → α)) (γ : ℝ) (hγ : 0 < γ)
    (hgap : (tensorExchangePenalty N α - ((2 * γ : ℝ) : ℂ) • (1 - P)).PosSemidef) :
    1 - (reading ρ P).re ≤
      (reading ρ (unorderedTensorExchangePenalty N α)).re / γ := by
  have h := positive_penalty_leakage_bound ρ (tensorExchangePenalty N α) P (2 * γ)
    (by positivity) hgap
  rwa [ordered_penalty_ratio_eq_unordered] at h

theorem unordered_penalty_zero_iff_antisym_range (ρ : State (Fin N → α)) :
    (reading ρ (unorderedTensorExchangePenalty N α)).re = 0 ↔
      LinearMap.range ρ.M.mulVecLin ≤ antisym N α :=
  (ordered_penalty_zero_iff_unordered ρ).symm.trans
    (tensor_penalty_zero_iff_antisym_range ρ)

theorem unordered_repeated_coordinate_probability_zero (ρ : State (Fin N → α))
    (hzero : (reading ρ (unorderedTensorExchangePenalty N α)).re = 0)
    {x : Fin N → α} (hx : ¬ Function.Injective x) :
    reading ρ (coordinateTest x) = 0 :=
  repeated_coordinate_probability_zero ρ
    ((ordered_penalty_zero_iff_unordered ρ).mpr hzero) hx

theorem unordered_slots_le_capacity (ρ : State (Fin N → α))
    (hzero : (reading ρ (unorderedTensorExchangePenalty N α)).re = 0) :
    N ≤ Fintype.card α :=
  slots_le_capacity_of_zero_penalty ρ
    ((ordered_penalty_zero_iff_unordered ρ).mpr hzero)

theorem unordered_rank_le_choose (ρ : State (Fin N → α))
    (hzero : (reading ρ (unorderedTensorExchangePenalty N α)).re = 0) :
    ρ.M.rank ≤ Nat.choose (Fintype.card α) N :=
  rank_le_choose_of_zero_penalty ρ
    ((ordered_penalty_zero_iff_unordered ρ).mpr hzero)

theorem unordered_entropy_le_log_choose (ρ : State (Fin N → α))
    (hzero : (reading ρ (unorderedTensorExchangePenalty N α)).re = 0) :
    entropy ρ.M ≤ Real.log (Nat.choose (Fintype.card α) N) :=
  entropy_le_log_choose_of_zero_penalty ρ
    ((ordered_penalty_zero_iff_unordered ρ).mpr hzero)

theorem unordered_saturated_isPure (ρ : State (Fin (Fintype.card α) → α))
    (hzero : (reading ρ
      (unorderedTensorExchangePenalty (Fintype.card α) α)).re = 0) :
    ρ.IsPure :=
  saturated_zero_penalty_isPure ρ
    ((ordered_penalty_zero_iff_unordered ρ).mpr hzero)

end DistinctionsDynamics.Exclusion
