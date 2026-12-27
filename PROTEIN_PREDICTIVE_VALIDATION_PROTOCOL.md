# Protein predictive validation protocol

Registered 27 December 2026, before any test-split structure was downloaded. The commit that adds
this file fixes the order of events: the test data arrive in a later commit.

This is a **held-out** test, not a prospective one. The structures already existed in the PDB, but
their coordinates and B-factors had not been read in this project.

## Question

Does the WCT backbone operator predict a measured property of proteins better than generic
geometry and better than conventional models?

## Prediction

The operator H = −d²/ds² + ⅔(κ² + τ²) is taken as the stiffness of a displacement amplitude along
the chain. At thermal equilibrium the variance at site *i* is proportional to (H⁻¹)ᵢᵢ. The
crystallographic B-factor is proportional to the variance of position, so

> within one protein, the Cα B-factor should rise with (H⁻¹)ᵢᵢ.

The unknown energy scale cancels in a rank correlation, so nothing is fitted. The derivation and its
assumption are in [PROTEIN_PHYSICAL_OBSERVABLE_REPORT.md](PROTEIN_PHYSICAL_OBSERVABLE_REPORT.md).

**Primary endpoint:** Cα B-factor profile of a chain. **Primary score:** Spearman ρ within a protein,
averaged over families with equal weight.

## Data

| Item | Rule |
|---|---|
| Source | wwPDB snapshot of 1 January 2026 |
| Entries | X-ray, 1.8 Å or better, one protein chain, 60–350 residues, at most 5% unknown residues |
| Families | MMseqs2 single linkage at 25% identity and 50% coverage; 3,136 families |
| Excluded | The families of the twelve structures already studied here |
| Representative | Best resolution, then alphabetical |
| Split | Random by family, seed 20261227: 200 development, 800 test |
| Rejected after download | Longest unbroken Cα segment below 60 residues or 90% of the chain; fewer than half of the B-factors distinct |
| Selenomethionine | Read as methionine |

`data/benchmark/cohort.json` lists every entry. Sequence and resolution alone decided it.

## Primary hypotheses

They are tested in order, each one-sided at 0.05. A hypothesis counts only if all earlier ones pass.

| | Hypothesis | Comparators | Decision |
|---|---|---|---|
| H1 | Mean ρ(WCT) > 0 | none | t-test over families |
| H2 | WCT beats generic geometry | shape-blind free chain; attractive −κ²/4 potential shifted to the same λ₀; torsion only | It must beat **each** one; the largest p decides |
| H3 | WCT beats conventional models | Gaussian network (7.3 Å); anisotropic network (15 Å); contact number (10 Å) | As for H2 |

**Acceptance criterion:** H1, H2 and H3 all pass. Otherwise the result is reported as a failure of
the present formulation.

## Secondary tests

| | Test | Side |
|---|---|---|
| S1 | Partial correlation of WCT with B, given both networks, contact number, distance from the centroid, free chain and local extension | two |
| S2 | Contact network with an added WCT on-site term (c = 0.003), minus the plain network | two |
| S3 | Gain from adding WCT to a ridge model trained on the development split only | one |
| S4 | WCT against Cα RMSF over three or more crystal structures of the same sequence | one |
| S5 | Ten WCT gaps against helix content plus radius of gyration, for telling same-fold pairs (TM ≥ 0.5) from different ones (TM < 0.4) at matched length | one |
| S6 | √λ₀ against melting temperature, given organism, length, helix content and mean potential | two |

S6 uses 1,210 proteins from the Meltome data, one per homology cluster. The analysis code was run on
these only with scrambled temperatures.

## Statistics

- **Unit:** one protein family. Intervals come from 10,000 bootstrap samples of families.
- **Shared folds:** the primary contrasts are repeated with families that share a fold (TM ≥ 0.5)
  resampled together.
- **Local p:** the test as written. **Global p:** Holm correction over all nine tests.
- **Sigma:** one-sided Gaussian equivalent of p. A sign-flip p is also given.
- **Calibration:** the H1 test is repeated on circularly shifted B-factor profiles.
- No p-value is given for scale covariance or for reproduced table values. They are identities.

## Controls and robustness

Shuffled potential, circularly shifted B-factors, coordinate noise of 0.1 and 0.3 Å, fixed instead
of free ends, 4 and 8 mesh points per residue, removal of five residues at each end, random
reversal of dihedral signs, the potential without the operator, and repeated crystal structures.

## Power

From the development standard deviations, with about 590 usable families, the smallest mean
difference detected with 80% power at 0.05:

| Contrast | SD | Detectable difference in ρ |
|---|---:|---:|
| H1 | 0.235 | 0.024 |
| WCT − free chain | 0.356 | 0.036 |
| WCT − attractive | 0.140 | 0.014 |
| WCT − torsion only | 0.062 | 0.006 |
| WCT − Gaussian network | 0.242 | 0.025 |

## What the development split showed

149 of 200 entries were usable. Mean ρ: WCT 0.096, attractive potential 0.103, free chain 0.101,
torsion only 0.082, contact number 0.560, Gaussian network 0.592, anisotropic network 0.600. S1
was −0.017 and S3 0.0001. With 4 or 8 mesh points per residue the WCT value was −0.043 and −0.008.

**Expected outcome:** H1 passes, H2 and H3 fail. The prediction, comparators and thresholds were
kept as they are, so that the test can fail.

## Choices made on development data

The WCT predictor has no adjustable part and was not changed. The network cut-offs are the usual
literature values. c = 0.003 was set as a small perturbation, because larger values (0.03 to 3) made
the network worse. The ridge weights come from the development split.

## Frozen files (SHA-256)

| File | SHA-256 |
|---|---|
| `scripts/benchmark/analyse.py` | `ed6946c12acf9a6f1bc714076fef5299f2ef8e62810de4305234616d5bf722c9` |
| `wct_protein/predictive.py` | `e43fca76861c0d9f4454597039a902a639eee44c9f66d7c742df68719fbba03e` |
| `wct_protein/backbone.py` | `c3cb1d22ed48b51bf0f1d71bee8685a89754f40397dc081852ef52a19e176fec` |
| `scripts/benchmark/fetch.py` | `097aa11603db8c21c4dbed154beff6278a271bcb24d6ee920fafdc05af05110f` |
| `data/benchmark/cohort.json` | `e020834953458ffd92367a387bdeab53ed8ff07ea17186de0ba5baeb49e8e94f` |
| `data/benchmark/stability.npz` | `e518122d1e2da0913425eb7090b7715e63a5a2703538b2ebf9365755e08f9d75` |
| `data/benchmark/stability_meta.json` | `d0dbb4b5d6ca8143463f95b332a8db350d757e66a49bd960aa1e09ee10c9a4ca` |

## Not tested

- **Folding and unfolding rates.** No curated rate table could be reached, and values were not typed
  in from memory.
- **Measured vibrational spectra** (neutron, terahertz). No per-protein data set was found.
- **A prospective arm.** Entries released after 1 January 2026 can be run through the same frozen
  code when a later snapshot is available. No such result exists yet.

## Changes after registration

The text above is unchanged since registration. The frozen code and thresholds were not changed.

1. **Correction to the opening statement.** It says no test-split structure had been downloaded.
   That is wrong for 40 of the 800. They had been fetched as matches to melting-temperature proteins
   (S6). Their B-factors were read only by the filter that rejects files with few distinct values, and
   were not compared with any prediction. 27 of the 40 passed the filters. Leaving those 27 out
   changes no decision: H2 has p = 0.0019 instead of 0.0018. The list is in
   `data/benchmark/early_downloads.json`.
2. **Added after the results were seen:** `scripts/benchmark/posthoc.py` and `tie_check.py`. Their
   output is exploratory and is labelled so wherever it is quoted.
