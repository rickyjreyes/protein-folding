# Release notes

## 0.1.0 (proposed, not released)

First release candidate intended for outside scrutiny. A research preview, not a validated tool.

**Added**

- `wct_protein`: PDB reading with checksums, the curvature–torsion operator, a second independent
  solver, knot identification, and control analyses.
- `scripts/reproduce.py`: recomputes every reported number and compares it with `results/`.
- Tests, hosted CI on two Python versions, and a hosted build of the Lean proofs.
- Documentation of the mathematics, data provenance, validation and results, and `CITATION.cff`.
- `LICENSE`: all rights reserved, with limited permission for non-commercial scientific review. Custom
  text, not yet reviewed by legal counsel.

**Confirmed**

- Tables 2–5 of the manuscript reproduce to every printed digit.
- Scale covariance is exact for any chain, and is now proved for the open discrete chain.

**Corrected or withdrawn**

- k₁ is not a stable property of a protein: it varies 37-fold between copies of one chain.
- The spectrum cannot determine a fold or knot type.
- "Mass hierarchy confirmed" is withdrawn: the most energetic curve is an unknot.
- The "74 proteins" are synthetic curves.
- 1Z3H is unknotted and 1XD3 is 5₂, not a trefoil and a figure-eight. Four protein names were wrong.

**Unchanged**

- Historical scripts, outputs and structures stay at their original paths, because the manuscript,
  tests and Lean documents refer to them.
