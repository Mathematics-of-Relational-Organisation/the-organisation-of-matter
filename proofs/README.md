# Proof guide for The Organisation of Matter

Theorems 1.1 to 1.3 recall Volume II. The one-quarter bound in Proposition 5.4 requires the stated block restriction. The proof of Proposition 5.5 and the enumeration in Theorem 7.1 combine written arguments and finite checks. Neither has a selected Lean proof.

The [audit record](verification.json) covers 301 modules. After correcting the references in the comments of `MroMatter.CompositeExchange` and `MroMatter.RecordedTransfer`, we rebuilt the four local modules and repeated the kernel replay. It reproduced the recorded results. All 22 selected theorem types matched.

The [result addresses](addresses.tsv) pair the earlier identifiers with printed numbers, pages and supporting modules. The [equation numbers](equations.tsv), [section numbers](sections.tsv) and [prerequisite table](prerequisites.tsv) locate the other references.

## Reading the evidence

Begin with the [manuscript](../the-organisation-of-matter.md) and the [page index](../results.csv). The [statement index](Statements.md) gives the type, assumptions and source of each selected Lean theorem. The [selection](selection.tsv) records its scope. A module beside an entry can establish a supporting step. Chapter references apply to an argument across the chapter.

The [module list](modules.tsv) assigns every source to a package. The [audit](verification.json) covers the loaded packages and includes generated declarations. Its totals overlap those of earlier volumes. The [paths](paths.json) record specific edges checked in declaration types or proof terms. The kernel replay uses the same Lean implementation on a clean base. It cannot assess the translation from the mathematical argument to the formal statement.

## Results

| Result | Series ID | Page | Selected support |
|---|---|---:|---|
| 1.1 · Coincidence and the exclusion floor | D.27 | 5 | See text or cited result |
| 1.2 · Inward holding and external capacity | D.28 | 5 | See text or cited result |
| 1.3 · Coherent exclusion and complete folds | D.29 | 6 | See text or cited result |
| 1.4 · Complete-fold readings and stationarity | D.30 | 6 | See text or cited result |
| 1.5 · Support counts and finite accounts | R.15 | 7 | See text or cited result |
| 1.6 · Finite complete pair certificate | D.36 | 8 | MroMatter.Exclusion, MroMatter.ExclusionUnordered |
| 1.7 · Many-constituent exclusion certificate | D.37 | 11 | MroMatter.Exclusion, MroMatter.ExclusionUnordered |
| 1.8 · Sharp many-constituent correlation floor | D.38 | 13 | MroMatter.Exclusion, MroMatter.ExclusionUnordered |
| 1.9 · Resolved signatures of a complete fold | D.39 | 14 | See text or cited result |
| 2.1 · Native stationarity within a finite algebra | R.46 | 16 | See text or cited result |
| 2.2 · Complete-fold consequence | R.62 | 17 | See text or cited result |
| 2.3 · Block release and full factorisation of a complete fold | O.36 | 18 | See text or cited result |
| 2.4 · A constituent exchange across two folds | M.25 | 20 | MroMatter.CompositeExchange |
| 2.5 · Core readings | M.7 | 21 | See text or cited result |
| 2.6 · Core-sensitive records and native constituent export | M.20 | 23 | See text or cited result |
| 3.1 · Finite occupation register | M.4 | 27 | See text or cited result |
| 3.2 · Occupation bridges | M.5 | 27 | See text or cited result |
| 3.3 · Finite collective ladder | M.6 | 28 | See text or cited result |
| 3.4 · Fold with a spectral shell | M.8 | 29 | See text or cited result |
| 3.5 · Parity and neutral elevation | M.9 | 30 | See text or cited result |
| 4.1 · Selection by retained readings | M.10 | 36 | See text or cited result |
| 4.2 · Correlated pair transfer | M.11 | 36 | See text or cited result |
| 4.3 · Conserved additive readings | M.15 | 37 | See text or cited result |
| 4.4 · Elementary sectors and additive types | M.30 | 39 | MroPersistence.Matter |
| 5.1 · Protection and conserved balances do not select a shell continuation | M.16 | 41 | See text or cited result |
| 5.2 · Complete phase range and support certificate | M.17 | 42 | See text or cited result |
| 5.3 · Equal output counts with different binding | M.31 | 43 | MroPersistence.Matter |
| 5.4 · Reassembly and loss of phase information | M.32 | 44 | MroPersistence.Matter |
| 5.5 · Transport of a binary distinction in a conversion | M.37 | 45 | See text or cited result |
| 6.1 · Phase-independent complete record law | M.18 | 47 | MroMatter.RecordedTransfer |
| 6.2 · Recorded first exit under fixed native shell extents | M.19 | 48 | MroMatter.RecordedTransfer |
| 6.3 · Survival and censored mean at fixed shell extent | M.21 | 50 | MroMatter.RecordedTransfer |
| 6.4 · Constant hazard and accumulated shell extent | M.22 | 51 | MroMatter.RecordedTransfer |
| 6.5 · Survival with fresh receivers | M.33 | 52 | MroPersistence.Matter |
| 7.1 · Two neutral carriers and a blocked intermediate | M.36 | 56 | See text or cited result |
