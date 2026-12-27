# Data provenance

## Source and integrity

The twelve structures are legacy-format files from the Worldwide Protein Data Bank (wwPDB). They
entered the repository on 2 February 2026 (commit `5987113`). The original download date was not
recorded.

- `data/manifest.json` holds each file's SHA-256, Git blob SHA-1, header data and chain sizes. The
  loader refuses a file whose checksum differs.
- All twelve files are byte-identical to the official wwPDB annual snapshots of 1 January 2025 and
  1 January 2026. Repeat the comparison with `python scripts/verify_upstream.py`.
- The Git blob SHA-1 values of the five manuscript files match Appendix B of the manuscript.
- wwPDB data are released under CC0 1.0. Please cite the primary publications below.

## Structures

`*` marks the five structures in the manuscript's Table 5.

| PDB | Protein | Organism | Resolution | Chain A segments (Cα) | Primary citation |
|---|---|---|---|---|---|
| 1CRN\* | Crambin | Crambe hispanica subsp. abyssinica | 1.5 Å | 46 | [10.1073/pnas.81.19.6014](https://doi.org/10.1073/pnas.81.19.6014) |
| 1J85\* | YibK methyltransferase (HI0766) | Haemophilus influenzae rd | 2.0 Å | 156 | [10.1002/prot.10323](https://doi.org/10.1002/prot.10323) |
| 1UBQ\* | Ubiquitin | Homo sapiens | 1.8 Å | 76 | [10.1016/0022-2836(87)90679-6](https://doi.org/10.1016/0022-2836(87)90679-6) |
| 1XD3\* | Ubiquitin hydrolase UCH-L3, with ubiquitin | Homo sapiens | 1.45 Å | 229 | [10.1074/jbc.m410770200](https://doi.org/10.1074/jbc.m410770200) |
| 1Z3H\* | Exportin Cse1 | Saccharomyces cerevisiae | 3.1 Å | 528, 329, 68 | [10.1016/j.molcel.2005.03.021](https://doi.org/10.1016/j.molcel.2005.03.021) |
| 2EFV | Hypothetical protein MJ0366 | Methanocaldococcus jannaschii dsm 2661 | 1.9 Å | 82 | [10.1016/j.bbrc.2016.11.052](https://doi.org/10.1016/j.bbrc.2016.11.052) |
| 2GUF | Vitamin B12 transporter BtuB | Escherichia coli | 1.95 Å | 56, 114, 368, 13 | [10.1016/j.jmb.2006.09.022](https://doi.org/10.1016/j.jmb.2006.09.022) |
| 2PTL | Protein L, light-chain-binding domain | Finegoldia magna | NMR, 21 models | 78 | [10.1021/bi00251a008](https://doi.org/10.1021/bi00251a008) |
| 3KZK | N-acetylornithine carbamoyltransferase (AOTCase) | Xanthomonas campestris pv. campestris | 1.9 Å | 299, 34 | [10.1074/jbc.c500005200](https://doi.org/10.1074/jbc.c500005200) |
| 3MLG | Designed tandem HP0242 chimera (2ouf-2x) | Helicobacter pylori | 2.29 Å | 80, 81 | [10.1073/pnas.1007602107](https://doi.org/10.1073/pnas.1007602107) |
| 4LRV | DNA sulfur-modification protein DndE | Escherichia coli | 2.5 Å | 1, 4, 72, 27 | [10.1038/cr.2012.66](https://doi.org/10.1038/cr.2012.66) |
| 6X7M | Decarboxylase/acyltransferase LnmK | Streptomyces atroolivaceus | 1.61 Å | 302 | [10.1021/acs.biochem.0c00893](https://doi.org/10.1021/acs.biochem.0c00893) |

## Selection rule

Fixed in the manuscript (§10.2, Appendix C) and implemented in `wct_protein/pdb.py`:

1. `ATOM` records of chain A, atom name `CA`, alternate location blank or `A`, in file order.
2. For NMR files, the first model unless another is requested.
3. Split where neighbouring Cα atoms are closer than 1 Å or farther than 5 Å apart.
4. Keep the longest segment; the first one if tied.

Consequence: modified residues stored as `HETATM` are skipped and appear as breaks. For 1Z3H the
rule keeps 528 of 925 residues.

**How the structures were chosen is not documented.** They mix common test proteins with proteins
believed to be knotted. They are not a representative sample.

## Corrections to names and labels

The historical scripts name some entries wrongly. The files' own headers are authoritative. The
scripts are left unchanged.

| PDB | Historical label | Correct |
|---|---|---|
| 1J85 | "Carbonic anhydrase II" | YibK methyltransferase; the 3₁ label is right |
| 2EFV | "YibK methyltransferase" | MJ0366; the 3₁ label is right |
| 1XD3 | "Ketol-acid reductoisomerase", figure-eight 4₁ | UCH-L3, computed 5₂ |
| 3KZK | "DehI", 6₁ | AOTCase, computed 3₁ |
| 1Z3H | "trefoil" | Exportin Cse1, computed unknotted |

## Data that are not protein data

`wct_protein_analysis/` and `wct_protein_analysis_v2/` contain metrics for 74 **generated** curves
(`ALPHA_`, `BETA_`, `COILED_`, `TREFOIL_`, `FIG8_`, `RANDOM_`). No protein was measured there.

`data/manuscript_reference.json` is a transcription of the numbers printed in Tables 2–5 of the
manuscript, used only for comparison.

## Benchmark data (`data/benchmark/`)

Cα coordinates, B-factors and sequences taken from the wwPDB snapshot of 1 January 2026 (CC0), and
melting temperatures from [doi:10.5281/zenodo.24504578](https://doi.org/10.5281/zenodo.24504578)
(CC BY 4.0; measurements from the Meltome Atlas, Jarzab et al. 2020). The melting-temperature file
keeps one protein per homology cluster and adds the matched structure. Selection rules are in the
[protocol](../PROTEIN_PREDICTIVE_VALIDATION_PROTOCOL.md); checksums are in the receipt files.
