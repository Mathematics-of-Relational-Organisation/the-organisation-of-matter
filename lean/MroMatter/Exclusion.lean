import DistinctionsDynamics.ProcessSelection
import DistinctionsCore.Fold
import DistinctionsCore.ZeroWeights

/-! # Exclusion certificates and their exact scope

These results connect actual positive matrix states, finite sums of positive
exchange tests, and the frozen DiR antisymmetric tensor space. They also prove
that an exchange-generated native act preserves its own exchange expectation.
The exclusion constraints are tested hypotheses; neither their universal
occurrence nor their physical identification is asserted.
-/

namespace DistinctionsDynamics.Exclusion

open DistinctionsCore Matrix
open scoped ComplexOrder MatrixOrder

section PositiveCertificates

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- The positive eigenspace projection of any Hermitian involution, including
the degenerate scalar involutions. -/
theorem plusProj_isProj_of_involution {g : Mat ι} (hg : g.IsHermitian)
    (hgg : g * g = 1) : IsProj (plusProj g) := by
  constructor
  · exact (Matrix.isHermitian_one.add hg).smul (by rw [isSelfAdjoint_iff]; simp)
  · unfold plusProj
    rw [Matrix.smul_mul, Matrix.mul_smul, smul_smul, Matrix.add_mul, Matrix.mul_add,
      Matrix.mul_add, Matrix.one_mul, Matrix.one_mul, Matrix.mul_one, hgg]
    rw [show (1 : Mat ι) + g + (g + 1) = (2 : ℂ) • (1 + g) by
      rw [two_smul]; abel]
    rw [smul_smul]
    congr 1
    norm_num

/-- Positivity turns the extremal exchange reading into an exact matrix
support constraint. No purity or faithfulness is required. -/
theorem negative_reading_iff_negative_action (ρ : State ι) {g : Mat ι}
    (hg : g.IsHermitian) (hgg : g * g = 1) :
    reading ρ g = -1 ↔ g * ρ.M = -ρ.M := by
  constructor
  · intro hr
    have hp := plusProj_isProj_of_involution hg hgg
    have hz : (ρ.M * plusProj g).trace = 0 := by
      change reading ρ (plusProj g) = 0
      rw [plusProj, reading_smul, reading_add, reading_one, hr]
      simp
    have hright := mul_eq_zero_of_trace_mul_eq_zero ρ.posSemidef hp.1 hp.2 hz
    have hleft : plusProj g * ρ.M = 0 := by
      have h := congrArg Matrix.conjTranspose hright
      simpa only [Matrix.conjTranspose_mul, hp.1.eq, ρ.isHermitian.eq,
        Matrix.conjTranspose_zero] using h
    have hsum : ρ.M + g * ρ.M = 0 := by
      have h := congrArg ((2 : ℂ) • ·) hleft
      simpa [plusProj, Matrix.smul_mul, smul_smul, Matrix.add_mul] using h
    exact eq_neg_of_add_eq_zero_right hsum
  · intro h
    rw [reading, Matrix.trace_mul_comm, h, Matrix.trace_neg, ρ.trace_one]

/-- The same extremal reading is equivalent to the actual support projection
being contained in the negative eigenspace. -/
theorem negative_reading_iff_negative_support (ρ : State ι) {g : Mat ι}
    (hg : g.IsHermitian) (hgg : g * g = 1) :
    reading ρ g = -1 ↔ g * suppProj ρ.M = -suppProj ρ.M := by
  rw [negative_reading_iff_negative_action ρ hg hgg]
  constructor
  · intro h
    simpa only [ownDensity_top] using
      ZeroWeights.mul_suppProj_of_mul_eq_neg hg hgg
        (show g ∈ (⊤ : StarSubalgebra ℂ (Mat ι)) from StarSubalgebra.mem_top) h
  · intro h
    calc g * ρ.M = g * (suppProj ρ.M * ρ.M) := by rw [suppProj_mul ρ.isHermitian]
      _ = -ρ.M := by rw [← Matrix.mul_assoc, h, Matrix.neg_mul, suppProj_mul ρ.isHermitian]

variable {J : Type*} [Fintype J]

/-- A finite sum of positive exchange tests; this is a diagnostic operator,
not a postulated energy or generator. -/
noncomputable def exchangePenalty (g : J → Mat ι) : Mat ι := ∑ j, plusProj (g j)

theorem exchangePenalty_posSemidef (g : J → Mat ι)
    (hg : ∀ j, (g j).IsHermitian) (hgg : ∀ j, g j * g j = 1) :
    (exchangePenalty g).PosSemidef :=
  Matrix.posSemidef_sum _ fun j _ => (plusProj_isProj_of_involution (hg j) (hgg j)).posSemidef

/-- A zero total positive penalty cannot hide cancellation between failed
exchange constraints. This applies to mixed states and singular states. -/
theorem exchangePenalty_zero_iff (ρ : State ι) (g : J → Mat ι)
    (hg : ∀ j, (g j).IsHermitian) (hgg : ∀ j, g j * g j = 1) :
    (reading ρ (exchangePenalty g)).re = 0 ↔ ∀ j, reading ρ (g j) = -1 := by
  have hn : ∀ j, 0 ≤ (reading ρ (plusProj (g j))).re := fun j =>
    (Complex.nonneg_iff.mp (trace_mul_nonneg ρ.posSemidef
      (plusProj_isProj_of_involution (hg j) (hgg j)).posSemidef)).1
  have hsum : (reading ρ (exchangePenalty g)).re =
      ∑ j, (reading ρ (plusProj (g j))).re := by
    simp [exchangePenalty, reading, Matrix.mul_sum, Matrix.trace_sum]
  rw [hsum, Finset.sum_eq_zero_iff_of_nonneg (fun j _ => hn j)]
  simp only [Finset.mem_univ, true_implies]
  constructor
  · intro hz j
    have hr : reading ρ (plusProj (g j)) = 0 :=
      Complex.ext (hz j) (reading_im ρ (plusProj_isProj_of_involution (hg j) (hgg j)).1)
    rw [plusProj, reading_smul, reading_add, reading_one] at hr
    have h2 : 1 + reading ρ (g j) = 0 := by
      exact (mul_eq_zero.mp hr).resolve_left (by norm_num)
    exact eq_neg_of_add_eq_zero_right h2
  · intro h j
    rw [plusProj, reading_smul, reading_add, reading_one, h j]
    simp

/-- When `P` is a projection, a proved lower spectral floor gives a
quantitative leakage certificate. The underlying trace inequality below
holds even for general matrices satisfying the displayed positive bound.
The floor is a theorem hypothesis about the diagnostic operator, not a new
universal bound on native dynamics. -/
theorem positive_penalty_leakage_bound (ρ : State ι) (H P : Mat ι) (γ : ℝ)
    (hγ : 0 < γ) (hgap : (H - (γ : ℂ) • (1 - P)).PosSemidef) :
    1 - (reading ρ P).re ≤ (reading ρ H).re / γ := by
  have h := (Complex.nonneg_iff.mp (trace_mul_nonneg ρ.posSemidef hgap)).1
  have heq : ((ρ.M * (H - (γ : ℂ) • (1 - P))).trace).re =
      (reading ρ H).re - γ * (1 - (reading ρ P).re) := by
    simp [reading, Matrix.mul_sub, Matrix.trace_sub,
      Matrix.trace_smul, ρ.trace_one]
  rw [heq] at h
  apply (le_div_iff₀ hγ).mpr
  nlinarith

end PositiveCertificates

section NativePreservation

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- A family's actual native act preserves every contained exchange reading,
with its own slope recomputed at the represented input. -/
theorem native_containing_exchange_reading (N : StarSubalgebra ℂ (Mat ι))
    (ρ : State ι) {g : Mat ι} (hg : g ∈ N) (t : ℝ) :
    reading (actState N ρ t) g = reading ρ g := reading_actState t hg

/-- Acting through the algebra generated by an exchange cannot create its
held-apart condition from a state that lacks it. -/
theorem exchange_native_heldApart_iff (ρ : State ι) (g : Mat ι) (t : ℝ) :
    HeldApart (actState (StarAlgebra.adjoin ℂ ({g} : Set (Mat ι))) ρ t) g ↔
      HeldApart ρ g := by
  simp only [HeldApart, likeness, native_containing_exchange_reading
    (StarAlgebra.adjoin ℂ ({g} : Set (Mat ι))) ρ (StarAlgebra.subset_adjoin ℂ _ rfl) t]

end NativePreservation

section TensorExclusion

variable {N : ℕ} {α : Type*} [Fintype α] [DecidableEq α]

theorem permMat_swap_isHermitian (i j : Fin N) :
    (permMat (α := α) (Equiv.swap i j)).IsHermitian := by
  ext x y
  simp only [Matrix.conjTranspose_apply, permMat_apply]
  have heq : x = y ∘ Equiv.swap i j ↔ y = x ∘ Equiv.swap i j := by
    constructor <;> intro h
    · rw [h]
      funext k
      simp [Function.comp_apply]
    · rw [h]
      funext k
      simp [Function.comp_apply]
  by_cases h : x = y ∘ Equiv.swap i j
  · simp only [ite_eq_left h, ite_eq_left (heq.mp h), star_one]
  · have h' : ¬ y = x ∘ Equiv.swap i j := fun h' => h (heq.mpr h')
    simp only [ite_eq_right h, ite_eq_right h', star_zero]

theorem permMat_swap_mul_self (i j : Fin N) :
    permMat (α := α) (Equiv.swap i j) * permMat (Equiv.swap i j) = 1 := by
  rw [permMat_mul, Equiv.swap_mul_self]
  ext x y
  simp [permMat_apply, Matrix.one_apply, eq_comm]

/-- The actual density range lies in the antisymmetric space exactly when
every plain pair exchange has its negative extremal reading. The coherent
common-coordinate choice is explicit in these permutation matrices. -/
theorem negative_pair_readings_iff_antisym_range (ρ : State (Fin N → α)) :
    (∀ i j : Fin N, i ≠ j → reading ρ (permMat (Equiv.swap i j)) = -1) ↔
      LinearMap.range ρ.M.mulVecLin ≤ antisym N α := by
  constructor
  · intro h
    rintro v ⟨w, rfl⟩ i j hij
    rw [Matrix.mulVecLin_apply, Matrix.mulVec_mulVec,
      (negative_reading_iff_negative_action ρ (permMat_swap_isHermitian i j)
        (permMat_swap_mul_self i j)).mp (h i j hij), Matrix.neg_mulVec]
  · intro h i j hij
    apply (negative_reading_iff_negative_action ρ (permMat_swap_isHermitian i j)
      (permMat_swap_mul_self i j)).mpr
    ext x y
    have hv := h (show ρ.M.mulVecLin (Pi.single y 1) ∈ LinearMap.range ρ.M.mulVecLin from
      ⟨Pi.single y 1, rfl⟩) i j hij
    change permMat (Equiv.swap i j) *ᵥ (ρ.M *ᵥ Pi.single y 1) =
      -(ρ.M *ᵥ Pi.single y 1) at hv
    rw [Matrix.mulVec_mulVec] at hv
    have hx := congrFun hv x
    simpa only [Matrix.mulVec_single_one, Matrix.col, Matrix.transpose_apply,
      Pi.neg_apply, Matrix.neg_apply] using hx

/-- The sum is over distinct ordered pairs. Using unordered pairs merely
rescales this diagnostic by two; it does not alter its zero set. -/
noncomputable def tensorExchangePenalty (N : ℕ) (α : Type*) [Fintype α] [DecidableEq α] :
    Mat (Fin N → α) :=
  exchangePenalty (fun p : {p : Fin N × Fin N // p.1 ≠ p.2} =>
    permMat (α := α) (Equiv.swap p.1.1 p.1.2))

/-- A finite positive matrix certificate for the entire antisymmetric
support, including mixed densities and the vacuous zero/one-slot cases. -/
theorem tensor_penalty_zero_iff_antisym_range (ρ : State (Fin N → α)) :
    (reading ρ (tensorExchangePenalty N α)).re = 0 ↔
      LinearMap.range ρ.M.mulVecLin ≤ antisym N α := by
  let g : {p : Fin N × Fin N // p.1 ≠ p.2} → Mat (Fin N → α) :=
    fun p => permMat (Equiv.swap p.1.1 p.1.2)
  have hg : ∀ p, (g p).IsHermitian := fun p =>
    permMat_swap_isHermitian (α := α) p.1.1 p.1.2
  have hgg : ∀ p, g p * g p = 1 := fun p =>
    permMat_swap_mul_self (α := α) p.1.1 p.1.2
  have hpen := exchangePenalty_zero_iff ρ g hg hgg
  change (reading ρ (exchangePenalty g)).re = 0 ↔ _
  constructor
  · intro h
    apply (negative_pair_readings_iff_antisym_range ρ).mp
    intro i j hij
    exact (hpen.mp h) ⟨(i, j), hij⟩
  · intro h
    apply hpen.mpr
    intro p
    exact (negative_pair_readings_iff_antisym_range ρ).mpr h p.1.1 p.1.2 p.2

/-- Repeated constituent coordinates force an entire density row to vanish,
not merely a cancelling sum of amplitudes in one pure-state expression. -/
theorem density_row_zero_of_repeated_coordinate (ρ : State (Fin N → α))
    (hρ : LinearMap.range ρ.M.mulVecLin ≤ antisym N α) {x : Fin N → α}
    (hx : ¬ Function.Injective x) (y : Fin N → α) : ρ.M x y = 0 := by
  have hv := hρ (show ρ.M.mulVecLin (Pi.single y 1) ∈ LinearMap.range ρ.M.mulVecLin from
    ⟨Pi.single y 1, rfl⟩)
  simpa only [Matrix.mulVecLin_apply, Matrix.mulVec_single_one, Matrix.col,
    Matrix.transpose_apply] using
    antisym_apply_eq_zero hv hx

/-- The fully resolved coordinate projection is a fixed test. -/
def coordinateTest (x : Fin N → α) : Mat (Fin N → α) := Matrix.diagonal (Pi.single x 1)

theorem coordinateTest_isProj (x : Fin N → α) : IsProj (coordinateTest x) := by
  constructor
  · apply Matrix.isHermitian_diagonal_iff.mpr
    intro y
    by_cases h : x = y <;> simp [h]
  · rw [coordinateTest, Matrix.diagonal_mul_diagonal]
    congr 1
    funext y
    by_cases h : x = y <;> simp [h]

theorem reading_coordinateTest (ρ : State (Fin N → α)) (x : Fin N → α) :
    reading ρ (coordinateTest x) = ρ.M x x := by
  simp [reading, coordinateTest, Matrix.trace, Matrix.mul_diagonal, Pi.single_apply, mul_ite]

/-- Zero probability for every repeated-coordinate outcome follows from the
positive exclusion certificate; it is not an independently imposed rule. -/
theorem repeated_coordinate_probability_zero (ρ : State (Fin N → α))
    (hzero : (reading ρ (tensorExchangePenalty N α)).re = 0) {x : Fin N → α}
    (hx : ¬ Function.Injective x) : reading ρ (coordinateTest x) = 0 := by
  rw [reading_coordinateTest]
  exact density_row_zero_of_repeated_coordinate ρ
    ((tensor_penalty_zero_iff_antisym_range ρ).mp hzero) hx x

/-- The slot-capacity bound follows from the density certificate and
repeated-coordinate cancellation, without assuming it as a size condition. -/
theorem slots_le_capacity_of_zero_penalty (ρ : State (Fin N → α))
    (hzero : (reading ρ (tensorExchangePenalty N α)).re = 0) : N ≤ Fintype.card α := by
  by_contra hN
  have hrep : ∀ x : Fin N → α, ¬ Function.Injective x := by
    intro x hx
    have hcard := Fintype.card_le_of_injective x hx
    exact hN (by simpa using hcard)
  apply ρ.M_ne_zero
  ext x y
  exact density_row_zero_of_repeated_coordinate ρ
    ((tensor_penalty_zero_iff_antisym_range ρ).mp hzero) (hrep x) y

/-- The antisymmetric dimension bound applies to an arbitrary certified
density, not only a pure vector. The dimension formula is imported from DiR. -/
theorem rank_le_choose_of_zero_penalty (ρ : State (Fin N → α))
    (hzero : (reading ρ (tensorExchangePenalty N α)).re = 0) :
    ρ.M.rank ≤ Nat.choose (Fintype.card α) N := by
  exact (Submodule.finrank_mono ((tensor_penalty_zero_iff_antisym_range ρ).mp hzero)).trans
    finrank_antisym_le

/-- The actual composite entropy is bounded by the certified antisymmetric
support dimension, using DiR's entropy-rank inequality. -/
theorem entropy_le_log_choose_of_zero_penalty (ρ : State (Fin N → α))
    (hzero : (reading ρ (tensorExchangePenalty N α)).re = 0) :
    entropy ρ.M ≤ Real.log (Nat.choose (Fintype.card α) N) := by
  obtain ⟨hentropy, hpos⟩ := entropy_le_log_rank ρ
  have hrank := rank_le_choose_of_zero_penalty ρ hzero
  exact hentropy.trans (Real.log_le_log (by exact_mod_cast hpos) (by exact_mod_cast hrank))

/-- At saturation, the finite positive test certifies a pure composite.
Purity is a consequence, not an assumption on the tested input density. -/
theorem saturated_zero_penalty_isPure (ρ : State (Fin (Fintype.card α) → α))
    (hzero : (reading ρ (tensorExchangePenalty (Fintype.card α) α)).re = 0) :
    ρ.IsPure := by
  have hle := entropy_le_log_choose_of_zero_penalty ρ hzero
  simp only [Nat.choose_self, Nat.cast_one, Real.log_one] at hle
  exact (entropy_eq_zero_iff _).mp (le_antisymm hle (entropy_nonneg _))

/-- A valid full two-cell matrix state outside the negative swap sector.
Thus existence of the stage and its exchange does not impose exclusion on
every state. The numerical value is the exact normalized matrix trace. -/
theorem blank_pair_swap_reading :
    reading (traceState (Fin 2 × Fin 2)) (swapMat (Fin 2)) = (1 / 2 : ℂ) := by
  have htr : (swapMat (Fin 2)).trace = 2 := by
    change (∑ x : Fin 2 × Fin 2, swapMat (Fin 2) x x) = 2
    rw [Fintype.sum_prod_type]
    simp only [Fin.sum_univ_two]
    norm_num [swapMat_apply]
  rw [reading_traceState, htr]
  norm_num [dim]

theorem blank_pair_not_heldApart :
    ¬ HeldApart (traceState (Fin 2 × Fin 2)) (swapMat (Fin 2)) := by
  norm_num [HeldApart, likeness, blank_pair_swap_reading]

end TensorExclusion

end DistinctionsDynamics.Exclusion
