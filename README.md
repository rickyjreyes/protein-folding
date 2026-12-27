# Protein backbone geometry in Wave Confinement Theory

**Richard J. Reyes** · [ORCID 0009-0005-5975-8718](https://orcid.org/0009-0005-5975-8718)

This repository computes the spectrum of a curvature–torsion operator on experimentally
determined protein backbones. It holds the code, structures, results and negative findings
behind the protein calculations in *Wave Confinement Theory: Spectral Scale Invariance from
Elementary Particles to the Cosmos*
([doi:10.5281/zenodo.25682647](https://doi.org/10.5281/zenodo.25682647), preprint, not peer
reviewed).

It analyses known structures. **It does not predict structures, simulate folding or solve
protein folding**, and it contains no prospective or held-out biological test.

## Results at a glance

| Question | Answer | Status |
|---|---|---|
| Does every mode gap scale as 1/size, leaving gap ratios unchanged? | Yes. Holds exactly for any chain, protein or not; error below 10⁻¹⁴ on five backbones | Proved, and verified numerically |
| Do the manuscript's protein values (Table 5) reproduce? | All 20 printed values, to every digit, with two independent solvers | Numerically verified |
| Is the log-frequency k₁ a stable property of a protein? | No. Nine copies of one chain in one crystal give k₁ from 159 to 5,899 | Falsified |
| Does the spectrum carry sequence-order information? | Not shown. No result survives correction for ten tests (smallest p = 0.016) | Unresolved |
| Does the spectrum determine the fold or the knot type? | No. Different folds, knotted and unknotted, share one spectrum exactly | Falsified, by construction |
| Does curvature energy rise with knot complexity? | No. The highest-energy curve in the original set is an unknot | Falsified |
| Does the operator predict a measured protein property? | Weakly. On 593 held-out families it correlates with B-factors at ρ = 0.12; a standard elastic network reaches 0.58, and WCT adds nothing to it | Registered test, acceptance criterion not met |
| Do proteins show a discrete spectrum or a Koide relation? | The 74-curve study used synthetic curves and does not support either | Not supported |

[docs/RESULTS_INVENTORY.md](docs/RESULTS_INVENTORY.md) classifies every claim and
[docs/VALIDATION.md](docs/VALIDATION.md) audits each empirical one.

![k1 varies widely under small coordinate noise and between copies of one protein](figures/k1_replicates.png)

*k₁ for the five manuscript backbones, its range under 0.1 Å coordinate noise, and its values
across copies of the same chain in one crystal.*

## Motivation

Wave Confinement Theory (WCT) proposes that the energy scales of confined waves are set by the
geometry of the path that confines them. Proteins are a useful test bed for the geometric part:
their backbones are real space curves with measured coordinates, some of them knotted. The
question asked here is narrow. What does the WCT curvature–torsion operator say about such a
curve, and how much of that is specific to proteins?

## Mathematics

A curve with curvature κ and torsion τ, parametrised by arclength *s*, gets the operator

$$H = -\frac{d^2}{ds^2} + \tfrac{2}{3}\left(\kappa^2 + \tau^2\right), \qquad H\psi_j = \lambda_j \psi_j .$$

The *mode gaps* are √λ₀, √λ₁, … (inverse length). Two consecutive gaps define

$$k_n = \frac{2\pi n}{\left|\ln\left(\sqrt{\lambda_1}/\sqrt{\lambda_0}\right)\right|} .$$

Enlarging the curve by a factor *a* multiplies κ, τ and d/ds by 1/*a*, so every λ scales as
1/*a*² and every *kₙ* is unchanged. On a backbone the operator is discretised with one site per
interior Cα atom and free (Neumann) ends. Derivations, the discretisation, the proofs and the
convergence tests are in [docs/MATHEMATICS.md](docs/MATHEMATICS.md).

### What is specific to WCT

| Ingredient | Origin |
|---|---|
| κ, τ, their discretisation, scale covariance, spectral bounds | General differential geometry and spectral theory |
| Knot types, closure, permutation tests | Standard methods |
| The repulsive potential with equal weights 2/3 | **WCT assumption.** The conventional thin-guide potential is −κ²/4, attractive |
| Reading √λ as an energy or mass, and kₙ as an observable log-frequency | **WCT hypothesis**, not tested by protein data |

The manuscript itself says the protein calculations "check geometric scaling, not a biological
energy spectrum" (§13.4). The five backbones obey the scaling law because every curve does, so
this agreement is a check of the implementation, not evidence for WCT.

## Main results

### Backbone spectra (manuscript Table 5)

| PDB, chain A | Protein | Cα used | √λ₀ (Å⁻¹) | τ rms (Å⁻¹) | k₁ |
|---|---|---:|---:|---:|---:|
| 1CRN | Crambin | 46 | 0.368000 | 0.445016 | 130.154627 |
| 1UBQ | Ubiquitin | 76 | 0.287390 | 0.536923 | 24.943725 |
| 1J85 | YibK methyltransferase | 156 | 0.341659 | 0.472048 | 67.188720 |
| 1Z3H | Exportin Cse1 | 528 of 925 | 0.317460 | 0.320954 | 139.513265 |
| 1XD3 | Ubiquitin hydrolase UCH-L3 | 229 | 0.347332 | 0.463234 | 135.687062 |

### How stable they are

- **√λ₀ is moderately stable**: 1% spread over nine copies of one chain (4LRV), 7.5% over 21
  NMR models (2PTL). It is an average of local bending, between 0.29 and 0.38 Å⁻¹ for all
  twelve structures.
- **k₁ is not.** It divides by the logarithm of two nearly equal numbers, which magnifies small
  errors. The six decimals above are computational precision, not physical precision.
- **Refining the mesh changes k₁.** On a smooth curve through the same atoms it settles at other
  values (1XD3: 136 becomes 3,243). For the manuscript's torus knots it does converge.
- **1UBQ's low √λ₀** comes from its last few residues. Removing two from each end moves it from
  0.287 to 0.370.

### Why the spectrum cannot determine a fold

The operator sees |τ| but not its sign, and nothing about contacts between distant residues.
Reversing the sign of any dihedral therefore gives a different fold with the same spectrum. For
the knotted protein 1J85, 31 single reversals avoid Cα clashes, and six of those folds are
unknotted.

Full tables: [results/tables.md](results/tables.md). More figures: [figures/](figures).

### Does it predict anything measured?

![Mean correlation with B-factors for each model](figures/benchmark_predictors.png)

*Correlation of each model with crystallographic B-factors on 593 protein families not used in
development.*

- [What the operator could predict, and why it falls short](PROTEIN_PHYSICAL_OBSERVABLE_REPORT.md)
- [Registered protocol](PROTEIN_PREDICTIVE_VALIDATION_PROTOCOL.md)
- [Results and significance](PROTEIN_STATISTICAL_SIGNIFICANCE.md)
- [Failures and dependencies](PROTEIN_FAILURE_AND_DEPENDENCY_INVENTORY.md)

## Install and reproduce

Python 3.11 or later, CPU only, no network needed after installation.

```bash
git clone https://github.com/rickyjreyes/protein-folding.git
cd protein-folding
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements-lock.txt
```

`requirements.txt` gives the supported ranges instead of exact versions.

| Command | What it does | Time |
|---|---|---|
| `python -m unittest discover -s tests` | Runs all tests | seconds |
| `python scripts/reproduce.py --check` | Recomputes every number in `results/` and compares it with the committed value (relative tolerance 10⁻⁶) | about 1–2 min |
| `python scripts/reproduce.py manuscript --check` | Only the manuscript's Tables 2–5 | seconds |
| `python scripts/make_figures.py` | Rebuilds figures and tables from `results/` | seconds |
| `python scripts/benchmark/analyse.py test` | Repeats the held-out test (also needs `requirements-benchmark.txt`) | about 4 min |
| `python scripts/verify_upstream.py` | Compares the structures with the official wwPDB snapshots (needs network) | seconds |
| `python scripts/legacy_cpu.py wct_knot_spectrum.py` | Runs a historical GPU script on a CPU | varies |
| `bash scripts/verify_local.sh --lean-only` | Builds the Lean proofs and audits their axioms (needs [elan](https://github.com/leanprover/elan)) | minutes |

For your own structure:

```python
from wct_protein import backbone, pdb

ca = pdb.longest_segment(pdb.read_ca("1CRN.pdb", chain="A"))
s = backbone.spectrum(ca)
print(s.gaps, s.k1)
```

## Data

Twelve wwPDB coordinate files are committed at the repository root. All are byte-identical to
the official wwPDB annual snapshots of 2025 and 2026, and `data/manifest.json` records their
SHA-256 checksums, which the loader verifies. Sources, selection rules, primary citations and
corrected protein names are in [docs/DATA_PROVENANCE.md](docs/DATA_PROVENANCE.md).

## Layout

```text
wct_protein/      supported package: PDB reading, operator, knot types, controls
scripts/          reproduce, figures, provenance checks, CPU runner for old scripts
data/             structure manifest; values printed in the manuscript
results/          machine-readable results, tables.md, table5.csv
figures/          PNG and PDF figures
tests/            unit, regression and recorded-finding tests
lean/             Lean 4 proofs about the historical scripts
PROTEIN_*.md      the held-out prediction test: derivation, protocol, results, failures
docs/             mathematics, inventory, validation, provenance, audit
*.pdb             the twelve structures
*.py (root), archive/, proof/, wct_protein_analysis*/   historical research record
```

The historical scripts and outputs are kept unchanged. Several carry claims that later checks
overturned; [docs/LEGACY_SCRIPTS.md](docs/LEGACY_SCRIPTS.md) gives the status of each.

## Limitations

- The spectral results use twelve structures chosen by hand; five have published values. Only the
  B-factor test has a sampling design and a holdout. There is no prospective prediction.
- The operator is a coarse Cα proxy. It has no side chains, solvent, sequence, contacts or
  energies, and cannot describe folding dynamics.
- It is compared with B-factors, variation between crystal structures and melting temperatures, but
  not with vibration frequencies or folding rates.
- k₁ depends strongly on noise, crystal copy, mesh and frame weights.
- Knot types come from an Alexander-polynomial test with random closure. They agree with the
  three PDB entries whose own records mention a knot; the others have not been checked against a
  knot database.
- The controls on the twelve structures were designed after seeing the published values, so they are exploratory.
- All checks were made within this project. Nobody independent has repeated them.

## Future work

1. Run the frozen B-factor test on structures released after 1 January 2026.
2. Replace k₁ with a statistic that has a usable error bar, or report it with one.
3. Add chirality and long-range contacts if the operator is meant to distinguish folds.
4. Check knot types against KnotProt.
5. Continue the open [issues](https://github.com/rickyjreyes/protein-folding/issues), in
   particular #12–#19 (formal proofs).

## Attribution, citation and licence

The WCT framework, the operator, the manuscript and the original research scripts are by
Richard J. Reyes. The `wct_protein` package, controls and documentation were prepared for this
release with AI assistance (Claude Code) and need the author's review. Cite this repository with
[CITATION.cff](CITATION.cff), and the manuscript for the theory.

**All rights reserved.** You may run this repository for non-commercial scientific review and
replication, and publish what you find. Any other use, including commercial use and
redistribution, needs the author's written permission, and no patent licence is granted. The
[LICENSE](LICENSE) has the full terms. It is a custom licence that legal counsel has not yet
reviewed. The PDB files are CC0 1.0, and other third-party material keeps its own licence.

### Related work by the author (preprints)

- *Wave Confinement Theory: Spectral Scale Invariance from Elementary Particles to the Cosmos*,
  2026. [doi:10.5281/zenodo.25682647](https://doi.org/10.5281/zenodo.25682647)
- *Rest Energy from Density-Weighted Loop Curvature: A Covariant Locking Principle*, 2025.
  [doi:10.5281/zenodo.20533537](https://doi.org/10.5281/zenodo.20533537)
- *The Geometry of Resonance: Wave Confinement Theory and the Emergence of Mass, Force, and
  Spacetime*, 2025. [doi:10.5281/zenodo.15644222](https://doi.org/10.5281/zenodo.15644222)

### Background literature

- H. Jensen and H. Koppe, *Ann. Phys.* 63, 586 (1971), and R. C. T. da Costa, *Phys. Rev. A* 23,
  1982 (1981): the geometric potential of a constrained particle.
  [doi:10.1016/0003-4916(71)90031-5](https://doi.org/10.1016/0003-4916(71)90031-5),
  [doi:10.1103/PhysRevA.23.1982](https://doi.org/10.1103/PhysRevA.23.1982)
- J. W. Alexander, *Trans. Amer. Math. Soc.* 30, 275 (1928): the knot polynomial.
  [doi:10.1090/S0002-9947-1928-1501429-1](https://doi.org/10.1090/S0002-9947-1928-1501429-1)
- K. Koniaris and M. Muthukumar, *Phys. Rev. Lett.* 66, 2211 (1991): chain reduction.
  [doi:10.1103/PhysRevLett.66.2211](https://doi.org/10.1103/PhysRevLett.66.2211)
- W. R. Taylor, *Nature* 406, 916 (2000), and P. Virnau, L. A. Mirny and M. Kardar, *PLoS Comput.
  Biol.* 2, e122 (2006): knots in proteins.
  [doi:10.1038/35022623](https://doi.org/10.1038/35022623),
  [doi:10.1371/journal.pcbi.0020122](https://doi.org/10.1371/journal.pcbi.0020122)
- H. M. Berman et al., *Nat. Struct. Biol.* 10, 980 (2003): the worldwide PDB.
  [doi:10.1038/nsb1203-980](https://doi.org/10.1038/nsb1203-980)
