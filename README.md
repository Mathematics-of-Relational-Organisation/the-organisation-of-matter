# The Organisation of Matter

*Exclusion, stable sectors and the records of conversion*

**Serdar Yaman** · [ORCID 0009-0005-8060-5126](https://orcid.org/0009-0005-8060-5126) · The Mathematics of Relational Organisation · Volume VII · Review edition · December 2026

[Read the PDF](the-organisation-of-matter.pdf) · [Manuscript](the-organisation-of-matter.md) · [Notation](CONVENTIONS.md) · [Sections](sections.csv) · [Result index](results.csv) · [Proofs](proofs/README.md) · [GitHub repository](https://github.com/Mathematics-of-Relational-Organisation/the-organisation-of-matter)

A particle type is specified here by what an admitted family of encounters preserves. We separate occupation counting from antisymmetric support, calculate the protection of a complete fold and construct an export of one constituent. For a finite conversion menu the stable sectors can be enumerated. In a five-dimensional sector, changing the emission phase can alter which outputs are independent while leaving all position probabilities fixed. For any known phase, the inverse acts return the intact output to the source with certainty. Copying the positions to inaccessible records lowers the best return probability within the sector to one quarter. A final example has 97 additive records and either 104 or 97 stable sectors, according to which intermediate changes are permitted.

## Reading the argument

Read first — Volume V · [*Persistence, Formation and Release*](https://doi.org/10.5281/zenodo.25221016).

Theorem 1.6 tests exclusion with finitely many measurements. Figure VII.1 follows the original fold through exchange and export. Figures VII.2 and VII.3 separate equal counts from equal correlations, and round counts from accumulated extent. Figure VII.4 shows which seven additive records conceal an extra sector. Table VII.1 summarises the evidence for each conclusion.

| Chapter | First entry | Page |
|---|---|---:|
| 1 · Exclusion, cost and the complete fold | Theorem 1.1 | 5 |
| 2 · Protection, opening and constituent export | Theorem 2.1 | 16 |
| 3 · Occupation, exterior readings and signed labels | Proposition 3.1 | 27 |
| 4 · Stable particle types for a specified interaction family | Proposition 4.1 | 36 |
| 5 · Conversion, binding and reassembly | Construction 5.1 | 41 |
| 6 · Emission, return and survival | Theorem 6.1 | 47 |
| 7 · Which neutral carrier can act? | Theorem 7.1 | 56 |

The [result addresses](proofs/addresses.tsv) pair all 35 earlier identifiers with their printed numbers and pages. The [equation numbers](proofs/equations.tsv) and [section numbers](proofs/sections.tsv) track the six equations and the consolidation of 47 sections into 30. The [prerequisite table](proofs/prerequisites.tsv) identifies the 48 results used from Volumes II–V.

## Evidence and reproduction

The 64-page manuscript has 35 numbered entries and four figures. The [proof guide](proofs/README.md) separates written arguments from formal support. The [statement index](proofs/Statements.md) gives the exact types of 22 selected theorems. The [Lean package](lean/README.md) contributes 4 local modules. The [kernel audit](proofs/verification.json) covers 301 modules and 12,538 logical declarations including prerequisites and generated terms.

The examples check [fold exchanges](examples/exchange.py) and [conversion sectors](examples/matter.py). Further [finite tests](examples/diagnostics.py) cover exclusion, occupation signs, binding, return and survival. They also check the top of the occupation ladder, two distinct shell gaps with the same detector reading, a double pole with zero residue and three schedules of recorded contacts. The channel examples separate covariance from mean preservation. The survival tests compare equal and unequal clock intervals and check the finite contrast at fixed shell extent. Three states illustrate how pairwise information can exceed, equal or fall below total correlation.

The [figure checks](examples/diagrams.py) recompute the plotted values and enumerate the 256 words to check the seven mergers.

The PDF, Markdown and [examples](examples/checks.py) can be used separately. For a local file check and the examples, run these commands in this directory with Python 3.10 or later.

~~~sh
python3 -B tools/release.py
make examples
~~~

For the full verification, unpack the software archives for Volumes I–V listed below beside this directory. Keep the directory names and versions in [DEPENDENCIES.json](DEPENDENCIES.json). Install Make, Poppler and the Lean toolchain specified in [lean-toolchain](lean/lean-toolchain). Run these commands here to obtain the pinned Mathlib caches in dependency order and check all six packages.

~~~sh
(cd ../what-present-relations-determine/lean && lake exe cache get)
(cd ../distinctions-in-relation/lean && lake exe cache get)
(cd ../native-dynamics-and-reachability/lean && lake exe cache get)
(cd ../records-and-prediction/lean && lake exe cache get)
(cd ../persistence-formation-and-release/lean && lake exe cache get)
(cd lean && lake exe cache get)
make check
~~~

Use `make pdf` with Pandoc, XeLaTeX and Poppler to regenerate the PDF and page indexes in a working copy. Check the [distributed files](SHA256SUMS) before typesetting. The [environment](ENVIRONMENT.md) records the reference toolchain.

## Citation and reuse

Serdar Yaman, *The Organisation of Matter — Exclusion, stable sectors and the records of conversion*. The Mathematics of Relational Organisation · Volume VII, review edition, December 2026. [10.5281/zenodo.25242311](https://doi.org/10.5281/zenodo.25242311)

For a formal claim, cite the section or result number, the Lean declaration and the [formal companion](CITATION.cff), version 1.0.0. [10.5281/zenodo.25242375](https://doi.org/10.5281/zenodo.25242375)

Use the exact sibling editions in [the dependency manifest](DEPENDENCIES.json). The digests refer to the corresponding `SHA256SUMS` files.

- Volume I · `what-present-relations-determine` · 1.0.0 · [Companion ZIP](https://doi.org/10.5281/zenodo.25184290)
- Volume II · `distinctions-in-relation` · 1.0.0 · [Companion ZIP](https://doi.org/10.5281/zenodo.25186574)
- Volume III · `native-dynamics-and-reachability` · 1.0.0 · [Companion ZIP](https://doi.org/10.5281/zenodo.25219010)
- Volume IV · `records-and-prediction` · 1.0.0 · [Companion ZIP](https://doi.org/10.5281/zenodo.25220280)
- Volume V · `persistence-formation-and-release` · 1.0.0 · [Companion ZIP](https://doi.org/10.5281/zenodo.25221018)

The [reference environment](ENVIRONMENT.md) lists the build tools and external dependencies.

**© 2026 Serdar Yaman. All rights reserved.**

Readers may download and read this review edition for personal use. This permission excludes redistribution, republication and sale, including print-on-demand copies. Applicable legal exceptions and independent platform permissions remain unaffected. See the [personal reading terms](LICENSE-DOCS). Only the original Lean 4 and Python code is released under [Apache 2.0](LICENSE-CODE). See [licence scope](LICENSING.md).

## Authorship and use of AI

Serdar Yaman developed the framework, chose the research questions and directed the work. He used large language models and AI agents extensively to develop and refine mathematical definitions, theorem statements and proofs, to produce the Lean formalisations and to draft and revise the text. The author takes responsibility for the mathematics, software and interpretations.
