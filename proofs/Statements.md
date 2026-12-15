# Selected Lean statements

Volume VII · The Organisation of Matter

The types expose implicit arguments. Each axiom list includes transitive dependencies. Paths start in the directory containing the sibling packages.

## 2.4 · MroMatter.CompositeExchange

[Source](../lean/MroMatter/CompositeExchange.lean) · `the-organisation-of-matter/lean/MroMatter/CompositeExchange.lean`

One-site survival polynomial after supplying the overlap. The fold and swap calculation is written.

~~~lean
DistinctionsDynamics.CompositeExchange.one_site_survival : ∀ (p : ℝ), 1 - p + p * (1 / 9) = 1 - 8 / 9 * p
~~~

Logical axioms · Classical.choice, Quot.sound, propext

## 4.4 · MroPersistence.Matter

Prerequisite source in Volume V · `persistence-formation-and-release/lean/MroPersistence/Matter.lean`

Selected finite identities. The encounter realisation, classification and optimisation arguments remain written. M.36 and M.37 have written arguments and finite checks only.

~~~lean
@DistinctionsDynamics.Matter.load_preserved : ∀ {ι : Type u_1} (a : ℤ) (n : ι → ℤ) (j : ι), a - 1 + (n j + 1) = a + n j
~~~

Logical axioms · propext

~~~lean
@DistinctionsDynamics.Matter.conserved_weights : ∀ {ι : Type u_1} [inst : Fintype ι] (w : ι → ℤ) (v a : ℤ) (n : ι → ℤ),
  v * (a - 1) + ∑ j, w j * (n j + 1) = v * a + ∑ j, w j * n j ↔ v = ∑ j, w j
~~~

Logical axioms · Classical.choice, Quot.sound, propext

## 5.3 · MroPersistence.Matter

Prerequisite source in Volume V · `persistence-formation-and-release/lean/MroPersistence/Matter.lean`

Selected finite identities. The encounter realisation, classification and optimisation arguments remain written. M.36 and M.37 have written arguments and finite checks only.

~~~lean
DistinctionsDynamics.Matter.two_steps : ∀ (r : ℝ),
  2 * r ^ 2 = 1 → -r * r + r * r = 0 ∧ r * r + r * r = 1 ∧ r * r + r * r = 2 * r ^ 2
~~~

Logical axioms · Classical.choice, Quot.sound, propext

~~~lean
DistinctionsDynamics.Matter.pair_determinant : ∀ (z : ℂ), 1 / 2 * (z / 2) - 1 / 2 * (1 / 2) = (z - 1) / 4
~~~

Logical axioms · Classical.choice, Quot.sound, propext

## 5.4 · MroPersistence.Matter

Prerequisite source in Volume V · `persistence-formation-and-release/lean/MroPersistence/Matter.lean`

Selected finite identities. The encounter realisation, classification and optimisation arguments remain written. M.36 and M.37 have written arguments and finite checks only.

~~~lean
@DistinctionsDynamics.Matter.individual_share : ∀ {ι : Type u_1} (p : ι → ℝ) [inst : Fintype ι] (d : ℝ),
  0 < d → ∑ i, p i ≤ 1 → ∑ i, p i / d ≤ 1 / d
~~~

Logical axioms · Classical.choice, Quot.sound, propext

## 6.5 · MroPersistence.Matter

Prerequisite source in Volume V · `persistence-formation-and-release/lean/MroPersistence/Matter.lean`

Selected finite identities. The encounter realisation, classification and optimisation arguments remain written. M.36 and M.37 have written arguments and finite checks only.

~~~lean
DistinctionsDynamics.Matter.idle_balance : ∀ (q a : ℝ), q * a + (1 - q) * a = a
~~~

Logical axioms · Classical.choice, Quot.sound, propext

~~~lean
DistinctionsDynamics.Matter.survival : ∀ (p : ℝ) (q : ℕ → ℝ),
  q 0 = 1 → (∀ (n : ℕ), q (n + 1) = q n * (1 - p)) → ∀ (n : ℕ), q n = (1 - p) ^ n
~~~

Logical axioms · Classical.choice, Quot.sound, propext

## 1.6, 1.7, 1.8 · MroMatter.Exclusion

[Source](../lean/MroMatter/Exclusion.lean) · `the-organisation-of-matter/lean/MroMatter/Exclusion.lean`

Exact exchange constraints, support and entropy consequences on the indicated tensor representation.

~~~lean
@DistinctionsDynamics.Exclusion.exchangePenalty_zero_iff : ∀ {ι : Type u_1} [inst : Fintype ι] [inst_1 : DecidableEq ι]
  {J : Type u_2} [inst_2 : Fintype J] (ρ : DistinctionsCore.State ι) (g : J → DistinctionsCore.Mat ι),
  (∀ (j : J), Matrix.IsHermitian (g j)) →
    (∀ (j : J), g j * g j = 1) →
      ((DistinctionsCore.reading ρ (DistinctionsDynamics.Exclusion.exchangePenalty g)).re = 0 ↔
        ∀ (j : J), DistinctionsCore.reading ρ (g j) = -1)
~~~

Logical axioms · Classical.choice, Quot.sound, propext

~~~lean
@DistinctionsDynamics.Exclusion.negative_pair_readings_iff_antisym_range : ∀ {N : ℕ} {α : Type u_1} [inst : Fintype α]
  [inst_1 : DecidableEq α] (ρ : DistinctionsCore.State (Fin N → α)),
  (∀ (i j : Fin N), i ≠ j → DistinctionsCore.reading ρ (DistinctionsCore.permMat (Equiv.swap i j)) = -1) ↔
    (Matrix.mulVecLin ρ.M).range ≤ DistinctionsCore.antisym N α
~~~

Logical axioms · Classical.choice, Quot.sound, propext

~~~lean
@DistinctionsDynamics.Exclusion.entropy_le_log_choose_of_zero_penalty : ∀ {N : ℕ} {α : Type u_1} [inst : Fintype α]
  [inst_1 : DecidableEq α] (ρ : DistinctionsCore.State (Fin N → α)),
  (DistinctionsCore.reading ρ (DistinctionsDynamics.Exclusion.tensorExchangePenalty N α)).re = 0 →
    DistinctionsCore.entropy ρ.M ≤ Real.log ↑((Fintype.card α).choose N)
~~~

Logical axioms · Classical.choice, Quot.sound, propext

## 1.6, 1.7, 1.8 · MroMatter.ExclusionUnordered

[Source](../lean/MroMatter/ExclusionUnordered.lean) · `the-organisation-of-matter/lean/MroMatter/ExclusionUnordered.lean`

Conversion of ordered to unordered penalties. The leakage estimate takes a gap as a hypothesis.

~~~lean
@DistinctionsDynamics.Exclusion.ordered_penalty_ratio_eq_unordered : ∀ {N : ℕ} {α : Type u_1} [inst : Fintype α]
  [inst_1 : DecidableEq α] (ρ : DistinctionsCore.State (Fin N → α)) (γ : ℝ),
  (DistinctionsCore.reading ρ (DistinctionsDynamics.Exclusion.tensorExchangePenalty N α)).re / (2 * γ) =
    (DistinctionsCore.reading ρ (DistinctionsDynamics.Exclusion.unorderedTensorExchangePenalty N α)).re / γ
~~~

Logical axioms · Classical.choice, Quot.sound, propext

~~~lean
@DistinctionsDynamics.Exclusion.unordered_leakage_bound_from_ordered_gap : ∀ {N : ℕ} {α : Type u_1} [inst : Fintype α]
  [inst_1 : DecidableEq α] (ρ : DistinctionsCore.State (Fin N → α)) (P : DistinctionsCore.Mat (Fin N → α)) (γ : ℝ),
  0 < γ →
    Matrix.PosSemidef (DistinctionsDynamics.Exclusion.tensorExchangePenalty N α - ↑(2 * γ) • (1 - P)) →
      1 - (DistinctionsCore.reading ρ P).re ≤
        (DistinctionsCore.reading ρ (DistinctionsDynamics.Exclusion.unorderedTensorExchangePenalty N α)).re / γ
~~~

Logical axioms · Classical.choice, Quot.sound, propext

~~~lean
@DistinctionsDynamics.Exclusion.unordered_rank_le_choose : ∀ {N : ℕ} {α : Type u_1} [inst : Fintype α]
  [inst_1 : DecidableEq α] (ρ : DistinctionsCore.State (Fin N → α)),
  (DistinctionsCore.reading ρ (DistinctionsDynamics.Exclusion.unorderedTensorExchangePenalty N α)).re = 0 →
    Matrix.rank ρ.M ≤ (Fintype.card α).choose N
~~~

Logical axioms · Classical.choice, Quot.sound, propext

## 6.1, 6.2, 6.3, 6.4 · MroMatter.RecordedTransfer

[Source](../lean/MroMatter/RecordedTransfer.lean) · `the-organisation-of-matter/lean/MroMatter/RecordedTransfer.lean`

Finite scalar recurrences supplied by the matrix construction. The positive asymptotic constant, mean limit and extent growth require the written estimates.

~~~lean
DistinctionsDynamics.RecordedTransfer.bias_eq_product : ∀ (a : ℕ → ℝ) (n : ℕ),
  DistinctionsDynamics.RecordedTransfer.bias a n = ∏ j ∈ Finset.range n, (1 - 2 * a j)
~~~

Logical axioms · Classical.choice, Quot.sound, propext

~~~lean
DistinctionsDynamics.RecordedTransfer.censored_firstExit_mean : ∀ (a : ℕ → ℝ) (n : ℕ),
  ∑ j ∈ Finset.range n, ↑(j + 1) * DistinctionsDynamics.RecordedTransfer.firstExit a j +
      ↑(n + 1) * DistinctionsDynamics.RecordedTransfer.survival a n =
    ∑ j ∈ Finset.range (n + 1), DistinctionsDynamics.RecordedTransfer.survival a j
~~~

Logical axioms · Classical.choice, Quot.sound, propext

~~~lean
DistinctionsDynamics.RecordedTransfer.firstExit_sum_add_survival : ∀ (a : ℕ → ℝ) (n : ℕ),
  ∑ j ∈ Finset.range n, DistinctionsDynamics.RecordedTransfer.firstExit a j +
      DistinctionsDynamics.RecordedTransfer.survival a n =
    1
~~~

Logical axioms · Classical.choice, Quot.sound, propext

~~~lean
DistinctionsDynamics.RecordedTransfer.constant_survival : ∀ (a : ℝ) (n : ℕ),
  DistinctionsDynamics.RecordedTransfer.survival (fun x => a) n = (1 - a) ^ n
~~~

Logical axioms · Classical.choice, Quot.sound, propext

~~~lean
DistinctionsDynamics.RecordedTransfer.correction_monotone : ∀ (a : ℕ → ℝ),
  (∀ (j : ℕ), a j < 1 / 2) → Monotone (DistinctionsDynamics.RecordedTransfer.correction a)
~~~

Logical axioms · Classical.choice, Quot.sound, propext

## Chapter 3 · DistinctionsDynamics.Part4.MechanicsAndMatter

Prerequisite source in Volume III · `native-dynamics-and-reachability/lean/DistinctionsDynamics/Part4/MechanicsAndMatter.lean`

Selected finite identities. The encounter realisation, classification and optimisation arguments remain written. M.36 and M.37 have written arguments and finite checks only.

~~~lean
@DistinctionsDynamics.antisym3_eq_smul_leviCivita3 : ∀ {v : (Fin 3 → Fin 3) → ℂ},
  (∀ (σ : Equiv.Perm (Fin 3)) (x : Fin 3 → Fin 3), v (x ∘ ⇑σ) = ↑↑(Equiv.Perm.sign σ) * v x) →
    v = v id • DistinctionsDynamics.leviCivita3
~~~

Logical axioms · Classical.choice, Quot.sound, propext

~~~lean
DistinctionsDynamics.beta_three_fermion_parity_obstruction : ¬Even (1 + 1 + 1) ∧ Even (1 + 1 + 1 + 1)
~~~

Logical axioms · Classical.choice, Quot.sound, propext

~~~lean
DistinctionsDynamics.ritz_additive_closure : ∀ (E1 E2 E3 : ℝ), E3 - E1 = E3 - E2 + (E2 - E1)
~~~

Logical axioms · Classical.choice, Quot.sound, propext
