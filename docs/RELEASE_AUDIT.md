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
- The older workflow, which used a self-hosted runner, now starts only by hand.
- Added notices to `WCT_RESULTS_SUMMARY.md` and to the synthetic-data folders.
- Historical code, outputs, structures and Git history are unchanged.

## Licence

The repository has no licence, so nobody may reuse the code beyond what the law and GitHub's terms
allow. **The author has to choose.** Recommendation:

| Content | Suggested licence | Why |
|---|---|---|
| Code | Apache-2.0, or MIT if brevity matters more | Permissive. Apache-2.0 includes an explicit patent grant from contributors: an advantage for users, but one to consider first if patents are planned |
| Text and figures | CC BY 4.0 | Same as the Zenodo preprints |
| `*.pdb` | None needed | Already CC0 1.0 |

After choosing, add a `LICENSE` file and a `license:` line to `CITATION.cff`.

## Known gaps

- No holdout or prospective test exists. See [VALIDATION](VALIDATION.md).
- Knot types are not compared with an external database.
- One historical script was too slow to finish and one needs network access.
- No independent person has reproduced the results.
