# Status of the historical scripts and outputs

These files are the original research record and are unchanged. Many print success messages that
do not depend on what was computed. Use this page, not those messages, to judge them.

All were run once on a CPU with `python scripts/legacy_cpu.py <script>`, which stands in for the
GPU library CuPy and writes to `.legacy-output/`. Numbers marked † are recomputed by
`scripts/reproduce.py`; the others come from that single run, and several scripts use unseeded
random numbers.

## Results that matter

| File | Claim or purpose | What it shows |
|---|---|---|
| `wct_knot_spectrum.py` | Energy hierarchy of knots | † The "5₂" curve is an unknot with the highest energy. The flow moves vertices by at most 0.014 |
| `archive/wct_protein_spectral.py`, `wct_results.csv` | Energies of five proteins | † Reproduced. Two labels are wrong, chains are merged, and energy rises instead of relaxing |
| `run_wct_batch.py` | Creates `wct_results.csv` | Does not run as committed: it calls `wct_protein_spectral.py`, now in `archive/`. Run that file per structure |
| `plot_wct_bands.py` | Plots the CSV | Inherits the wrong labels. Not run |
| `wct_knotted_proteins.py` | Knotted-protein study | Needs network access to rcsb.org. Not run. Names of 1J85, 2EFV, 1XD3 and 3KZK are wrong |
| `archive/protein_topology_wct.py`, `archive/protein_topology_wct_v2.py` | "74 proteins" | † Synthetic curves. Version 2 itself concludes that a discrete spectrum is not supported |
| `wct_topology_flow.py` | Topology survives the flow | † The computed gradient is zero, so nothing moves (also proved in Lean) |
| `wct_topology_gradient_reference.py` | Corrected per-vertex gradient | Reference code, covered by tests |
| `wct_linking_analysis.py` | Linking numbers | † `hopf_link` is correct (−1.000). `hopf_link_torus` curves intersect. `hopf_link_parametric` is unlinked |
| `wct_pdb_transport.py` | Dihedral closure on proteins | 1UBQ is not distinguished from random chains |
| `wct_dimensional_locking.py` | Three dimensions are special | Refuted for this statistic (Lean). In our run the update overflowed and no chain survived in either dimension |

## Dynamics and stability experiments

| File | What it shows |
|---|---|
| `arc_length.py`, `self_avoidance.py` | The control circle was expected to collapse and did not: 94% and 32% of its size remained |
| `wct_length_constraint.py` | Reports that helices are not topologically protected |
| `wct_mass_gap.py` | Energies stay constant (same zero gradient); the reported gap only reflects the two starting curves |
| `wct_triplet_borromean_closure.py` | Prints fixed ✓ statements whatever the result; energies do not change |
| `wct_trefoil_annealed.py` | Diverges, to an energy near 9 × 10³⁶ |
| `wct_self_avoiding_trefoil.py` | Stopped after 240 s at step 50 on a CPU. **Result not reproduced** |
| `wct_two_loop_linked.py` | Winding −1 kept while energy falls; exploratory |
| `wct_spectral_loop.py` | Energy decreases steadily; exploratory |
| `knot_invariants.py` | Writhe and twist are computed. Its "Hopf link" is unlinked (linking number 0.003) |
| `wct_quark_suite.py` | The "figure-eight" passes through itself twice, so it is not a knot. Its triplet and proton binding checks print True; its quark-isolation and hydrogen-scale checks print False |
| `archive/protein_holonomy.py`, `archive/protein_holonomy_gated.py` | Both end at winding number 0 |
| `archive/protein_pruning.py` | Survival 0.535, "weak pruning" by its own criterion |
| `archive/protein_saturation.py` | No state reaches saturation |
| `archive/wct_irreversible.py` | Unknot and triplet are reversible; trefoil return distance 9 × 10⁻⁴ |
| `archive/wct_chirality_confinement_proof.py` | Mean chirality 5.5 × 10⁻⁶ ± 4.9 × 10⁻⁴, consistent with zero, although the text says it is forced |
| `archive/wct_constraint_compatability_test.py`, `archive/wct_triplet_closure_test.py` | Arithmetic illustrations; no data |

## `proof/`: particle-physics derivations

These are not protein results and are not proofs in the mathematical sense.

| File | What it shows |
|---|---|
| `wct_step1_eta.py` | Finds a root for k = 2 to 5; the k = 1 solution has residual 4.6, so it is not a root |
| `wct_step2_alpha.py` | α is 3.2 times too large |
| `wct_alpha.py` | α is off by a factor of 4.2 |
| `wct_step3_koide.py` | Q = 2/3 follows from the assumed formula at s = 1/2 |
| `wct_koide.py` | Q = 0.33; electron mass off by a factor of about 3,100 |
| `wct_complete_derivation.py` | Prints "PROVED" and "CLOSED" beside muon 0.00 MeV and tau 0.03 MeV |
| `wct_juno.py` | States a single number, Δm² ≈ 1.56 × 10⁻⁴ eV², for JUNO. Not evaluated here |

## Documents and images

| File | Status |
|---|---|
| `WCT_RESULTS_SUMMARY.md` | Superseded. Kept in full under a notice |
| `wct_knot_spectrum.png`, `wct_knotted_proteins.png`, `wct_length_constraint_test.png` | Historical output with the original labels |
| `wct_protein_analysis/`, `wct_protein_analysis_v2/` | Synthetic data, see [DATA_PROVENANCE](DATA_PROVENANCE.md#data-that-are-not-protein-data) |
