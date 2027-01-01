# Failures, inconclusive results and dependencies

## Failed

| # | Claim tested | Result |
|---|---|---|
| F1 | WCT predicts B-factors better than conventional models | Failed by 0.43 to 0.47 in ρ |
| F2 | WCT adds information beyond conventional predictors | None detected: −0.005, p = 0.41 |
| F3 | A WCT term improves a contact network | It makes it slightly worse: −0.004 |
| F4 | The WCT spectrum recognises folds better than helix content and size | Failed: AUC 0.60 against 0.88 |
| F5 | The B-factor signal belongs to the continuous operator | It disappears with 4 or 8 mesh points per residue |
| F6 | Signed twist gives the open-chain operator a sense of handedness | It is removed exactly by a phase change |
| F7 | Keeping all frame components strengthens the prediction | It removes all dependence on shape |

## Inconclusive

| # | Question | Why |
|---|---|---|
| U1 | Does WCT beat generic geometry? | Passed as registered (p = 0.0018), but p = 0.07 when shared folds are grouped |
| U2 | Is √λ₀ related to melting temperature? | r = 0.056, p = 0.055 locally, 0.22 globally |
| U3 | Do small learned gains from WCT matter? | +0.0003 in ρ, global p = 0.07 |

## Not tested

| # | Endpoint | What is missing |
|---|---|---|
| N1 | Vibration frequencies | A stiffness and a mass from the theory; a per-protein data set |
| N2 | Folding and unfolding rates | A curated rate table; none could be reached |
| N3 | NMR order parameters and ensembles | Not collected |
| N4 | Prospective prediction | Structures released after 1 January 2026, run through the frozen code |
| N5 | Independent repetition | Nobody outside this project has repeated the work |

## Earlier findings, unchanged

The 20 table values still reproduce. k₁ is still unstable, the spectrum still cannot determine fold or
knot type, and the sequence-order and knot-complexity results are still negative. See
[docs/RESULTS_INVENTORY.md](docs/RESULTS_INVENTORY.md).

## What the conclusions depend on

| Dependency | If it is wrong |
|---|---|
| Displacement along a single frame direction (added premise) | The link from H to B-factors has no basis. The test rejects this link, not every possible use of WCT |
| B-factors measure thermal motion | They also contain crystal packing, disorder and refinement choices. All models were scored on the same values |
| One Cα per residue | The WCT signal vanishes on a finer mesh |
| MMseqs2 families at 25% identity | Distant relatives may remain in both splits. Grouping by fold weakens H2 only |
| Single-chain X-ray entries, 1.8 Å or better, 60–350 residues, nearly complete | Results may not carry over to complexes, membrane proteins, disordered chains or NMR structures. "Single chain" describes the deposited file, not the biological assembly |
| Rejections after download | 207 of 800 test entries were left out: 191 with chain breaks, 4 too short, 12 without a PDB-format file |

## Procedural faults

- The protocol said that no test structure had been downloaded. 40 had been. The correction and its
  effect are in the [protocol](PROTEIN_PREDICTIVE_VALIDATION_PROTOCOL.md#changes-after-registration).
- `analyse.py` stores σ for S2 without its sign. The effect is negative.
- The free chain is mirror-symmetric, and residues with equal contacts tie in the Gaussian network. The
  registered code lets roundoff order these ties, so single-protein scores shift between machines, by up
  to 0.02 for the free chain. With ties ranked as ties, H2 has p = 0.0019 instead of 0.0018 and no decision
  changes (`results/benchmark/test_ties.json`).
- The frozen `free_chain` uses a pseudo-inverse cut-off that newer NumPy can miss, which spoils its
  profile. The registered run used the versions in `requirements-lock.txt`, and its scores agree with the
  exact formula. Run the registered analysis with the lock file only.

## Sources

| Input | Source | Terms |
|---|---|---|
| Structures and sequences | wwPDB snapshot of 1 January 2026 | CC0 |
| Melting temperatures | [doi:10.5281/zenodo.24504578](https://doi.org/10.5281/zenodo.24504578), from the Meltome Atlas (Jarzab et al. 2020) | CC BY 4.0 |
| Clustering | MMseqs2, release 15-6f452 | Not redistributed |
| Structure comparison | tmtools (TM-align) | Not redistributed |

Checksums of every downloaded file are in `data/benchmark/*_receipt.json`, `stability_meta.json` and
`cohort.json`.

## Reproduce

Offline, from the committed data:

```bash
pip install -r requirements-lock.txt -r requirements-benchmark.txt
```

```bash
OPENBLAS_NUM_THREADS=1 python scripts/benchmark/analyse.py test
```

```bash
python scripts/benchmark/posthoc.py && python scripts/benchmark/tie_check.py && python scripts/benchmark/make_figures.py
```

The analysis takes about four minutes on four cores. To rebuild the data from the archive, see the
headers of `build_cohort.py`, `fetch.py` and `build_stability.py` in `scripts/benchmark/`.
