# Dihedral-sign isospectrality manuscript

[PDF](main.pdf) | [LaTeX](main.tex) | [Evidence map](evidence-map.json)

Public source revision: `cbf3bebf58fb8be54ac8c0025ae4a41029fab559`. This standalone exposition preserves the analytic Proposition 4 in `docs/MATHEMATICS.md` and existing data in `results/controls.json`. The related Lean dihedral symmetry declarations do **not** formalize this discrete matrix theorem or knot isotopy. Reported knot classes refer to stochastic closures of open chains. No new Lean proof, numerical run or continuum theorem.

Existing [CI 52098001518](https://github.com/rickyjreyes/protein-folding/actions/runs/52098001518) reports success at the pinned commit; no separate fresh audit is asserted. Build with `pdflatex -interaction=nonstopmode -halt-on-error main.tex` twice. Author-review draft; OpenAI ChatGPT assisted in manuscript preparation.

Compiled PDF: 3 pages. Both LaTeX passes succeeded, with no overfull boxes or unresolved references on the final pass. Every page rendered and inspected; text and page bounds checked.

- PDF SHA-256: `76b2c016d9eac1b3f17ef75ac278271dcbf48dc549f729cb1acc448275d766c1`
- LaTeX SHA-256: `a87a7b414e063ff4971befe9afc0624ede81538ad8bf203de25352ff510735ed`
