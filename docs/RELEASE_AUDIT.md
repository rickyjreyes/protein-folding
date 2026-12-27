# Release audit

Audit of revision `898cab8`, the revision cited by the manuscript, made on 27 December 2026 with AI
assistance. Items that need the author's private decision were reported to the author directly and
are not described here.

## Checks

| Area | Method | Result |
|---|---|---|
| Credentials | Pattern scan of the full diff history of all branches for keys, tokens and passwords | None found |
| Lost research | All branches, issues and pull requests compared with `main` | No research file was ever deleted; other branches hold earlier versions of merged work |
| Structures | Compared byte for byte with wwPDB snapshots | 12 of 12 identical |
| Manuscript | Supplied PDF compared with the published preprint | Identical (MD5 `20e36ccf15b0384d79559883f0169456`) |
| Manuscript tables 2–5 | Independent reimplementation | All printed digits agree |
| Historical scripts | Each run once on a CPU | See [LEGACY_SCRIPTS](LEGACY_SCRIPTS.md) |
| Lean proofs | Built and audited by CI on a GitHub-hosted machine | See the CI status of the release commit |
| DOIs | Each cited DOI looked up in the DOI registry | All registered |

A pattern scan can miss secrets of unusual form.

## Changes made

- Added a supported package, tests, controls, machine-readable results, figures, documentation,
  citation metadata and hosted CI.
- The older workflow, `lean-rigid-translation.yml`, now starts only by hand and runs on
  GitHub-hosted machines. No workflow in this repository uses a self-hosted runner.
- Added notices to `WCT_RESULTS_SUMMARY.md` and to the synthetic-data folders.
- Historical code, outputs, structures and Git history are unchanged.

## Licence

The author chose the most protective option: all rights reserved, with permission only for
non-commercial scientific review and replication, and no patent licence. See
[LICENSE](../LICENSE). This is a custom text, not a standard open-source licence, and
legal counsel has not yet reviewed it. It does not withdraw rights granted earlier.

| Content | Terms |
|---|---|
| Code, text and figures | [LICENSE](../LICENSE) |
| `*.pdb` | CC0 1.0 |
| Preprints on Zenodo, including the code printed in the manuscript's Appendix C | CC BY 4.0, as published there |

## Known gaps

- No holdout or prospective test exists. See [VALIDATION](VALIDATION.md).
- Knot types are not compared with an external database.
- One historical script was too slow to finish and one needs network access.
- No independent person has reproduced the results.
