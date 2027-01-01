# Dihedral-sign isospectrality manuscript

[PDF](main.pdf) | [LaTeX](main.tex) | [Evidence map](evidence-map.json)

Public source revision: `cbf3bebf58fb8be54ac8c0025ae4a41029fab559`. This standalone exposition preserves the analytic Proposition 4 in `docs/MATHEMATICS.md` and existing data in `results/controls.json`. The related Lean dihedral symmetry declarations do **not** formalize this discrete matrix theorem or knot isotopy. Reported knot classes refer to stochastic closures of open chains. No new Lean proof, numerical run or continuum theorem.

Existing [CI 52098001518](https://github.com/rickyjreyes/protein-folding/actions/runs/52098001518) reports success at the pinned commit; no separate fresh audit is asserted. Build with `pdflatex -interaction=nonstopmode -halt-on-error main.tex` twice. Author-review draft; OpenAI ChatGPT assisted in manuscript preparation.

Compiled PDF: 3 pages. Both LaTeX passes succeeded, with no overfull boxes or unresolved references on the final pass. Every page rendered and inspected; text and page bounds checked.

- PDF SHA-256: `9cd3e9a0b099b9d2f9105f0330c70ee9b445a0a815c44389098ab6634c224120`
- LaTeX SHA-256: `3489cbdca502ce092cef1d0e6705df8032f2ac21e0e1b5b2238b6a1718efe1d9`
